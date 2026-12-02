use crate::{Error, Provenance};
use futures_util::future::{Either, select};
use http_body_util::{BodyExt, Empty};
use hyper::{Request, body::Bytes, header};
use hyper_rustls::{HttpsConnector, HttpsConnectorBuilder};
use hyper_util::{
    client::legacy::{Client, connect::HttpConnector},
    rt::TokioExecutor,
};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader, Read, Write},
    path::{Path, PathBuf},
    sync::{
        OnceLock,
        atomic::{AtomicBool, Ordering},
    },
    time::{Duration, SystemTime, UNIX_EPOCH},
};
use tokio::{runtime::Runtime, time};
use url::Url;

pub(crate) const CACHE_LIFETIME: Duration = Duration::from_secs(86_400);
const CACHE_HEADER_LIMIT: u64 = 8_192;
const CACHE_SIZE_LIMIT: u64 = 512 * 1024 * 1024;
const MAX_REDIRECTS: usize = 3;
const RESPONSE_TIMEOUT: Duration = Duration::from_secs(25);

#[derive(Clone, Copy)]
pub(crate) enum Accept {
    Json,
    Binary,
}

impl Accept {
    fn mime(self) -> &'static str {
        match self {
            Self::Json => "application/json",
            Self::Binary => "*/*",
        }
    }
}

type HttpClient = Client<HttpsConnector<HttpConnector>, Empty<Bytes>>;

pub(crate) struct Transport {
    cache: PathBuf,
    http: OnceLock<Result<HttpClient, String>>,
    runtime: Runtime,
}

pub(crate) struct Response {
    pub(crate) body: Vec<u8>,
    pub(crate) provenance: Provenance,
}

impl Transport {
    pub(crate) fn new(cache: PathBuf) -> Result<Self, Error> {
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(1)
            .thread_name("protein-reference")
            .enable_all()
            .build()?;
        Ok(Self {
            cache,
            http: OnceLock::new(),
            runtime,
        })
    }

    fn client(&self) -> Result<&HttpClient, Error> {
        self.http
            .get_or_init(|| {
                let https = HttpsConnectorBuilder::new()
                    .with_provider_and_native_roots(rustls::crypto::ring::default_provider())
                    .map_err(|error| error.to_string())?
                    .https_only()
                    .enable_http1()
                    .build();
                Ok(Client::builder(TokioExecutor::new()).build(https))
            })
            .as_ref()
            .map_err(|message| Error::Network(message.clone()))
    }

    pub(crate) fn get(
        &self,
        address: &str,
        accept: Accept,
        limit: usize,
        cancel: &AtomicBool,
    ) -> Result<Response, Error> {
        check_cancel(cancel)?;
        let url = public_url(address)?;
        let key = digest(format!("{} {}", accept.mime(), url).as_bytes());
        let path = self.cache.join(key);
        let cached = read_cache(&path, limit).ok();
        check_cancel(cancel)?;
        if cached.as_ref().is_some_and(|entry| {
            unix_time().saturating_sub(entry.provenance.retrieved_at_unix)
                < CACHE_LIFETIME.as_secs()
        }) {
            return cached.ok_or(Error::Data("The cached record is unavailable."));
        }

        let result = self.request(url, accept, limit, RESPONSE_TIMEOUT, false, cancel);
        match result {
            Ok(response) => {
                let _ = write_cache(&path, &response);
                Ok(response)
            }
            Err(error @ (Error::Network(_) | Error::Timeout | Error::Status(429 | 500..=599))) => {
                cached.ok_or(error)
            }
            Err(error) => Err(error),
        }
    }

    pub(crate) fn download_fresh(
        &self,
        address: &str,
        accept: Accept,
        limit: usize,
        timeout: Option<Duration>,
        cancel: &AtomicBool,
    ) -> Result<Response, Error> {
        self.request(
            public_url(address)?,
            accept,
            limit,
            timeout.unwrap_or(RESPONSE_TIMEOUT),
            true,
            cancel,
        )
    }

    pub(crate) fn read_scoped(&self, scope: &str, address: &str, limit: usize) -> Option<Response> {
        let path = self
            .cache
            .join(digest(format!("{scope} {address}").as_bytes()));
        read_cache(&path, limit).ok()
    }

    pub(crate) fn store_scoped(&self, scope: &str, address: &str, response: &Response) -> bool {
        let path = self
            .cache
            .join(digest(format!("{scope} {address}").as_bytes()));
        write_cache(&path, response).is_ok()
    }

    fn request(
        &self,
        url: Url,
        accept: Accept,
        limit: usize,
        timeout: Duration,
        refresh: bool,
        cancel: &AtomicBool,
    ) -> Result<Response, Error> {
        check_cancel(cancel)?;
        let result = self.runtime.block_on(async {
            let request = time::timeout(timeout, self.download(url, accept, limit, refresh));
            match select(Box::pin(wait_for_cancel(cancel)), Box::pin(request)).await {
                Either::Left(((), _)) => Err(Error::Canceled),
                Either::Right((result, _)) => result.map_err(|_| Error::Timeout)?,
            }
        });
        check_cancel(cancel)?;
        result
    }

    async fn download(
        &self,
        mut url: Url,
        accept: Accept,
        limit: usize,
        refresh: bool,
    ) -> Result<Response, Error> {
        let client = self.client()?;
        for redirects in 0..=MAX_REDIRECTS {
            let mut request = Request::get(url.as_str())
                .header(
                    header::USER_AGENT,
                    concat!("cargogene/", env!("CARGO_PKG_VERSION")),
                )
                .header(header::ACCEPT, accept.mime());
            if matches!(accept, Accept::Json) {
                request = request.header(header::CONTENT_TYPE, "application/json");
            }
            if refresh {
                request = request.header(header::CACHE_CONTROL, "no-cache");
            }
            let request = request.body(Empty::new()).map_err(|_| Error::Address)?;
            let response = client.request(request).await.map_err(network_error)?;
            let status = response.status();
            if matches!(status.as_u16(), 301 | 302 | 303 | 307 | 308) && redirects < MAX_REDIRECTS {
                let location = response
                    .headers()
                    .get(header::LOCATION)
                    .and_then(|value| value.to_str().ok())
                    .ok_or(Error::Address)?;
                let target = url.join(location).map_err(|_| Error::Address)?;
                let next = public_url(target.as_str())?;
                if next.origin() != url.origin() {
                    return Err(Error::Address);
                }
                url = next;
                continue;
            }
            if !status.is_success() {
                return Err(Error::Status(status.as_u16()));
            }
            if let Some(value) = response.headers().get(header::CONTENT_LENGTH)
                && value
                    .to_str()
                    .ok()
                    .and_then(|length| length.parse::<u64>().ok())
                    .is_some_and(|length| length > limit as u64)
            {
                return Err(Error::Limit);
            }
            let release = response
                .headers()
                .get("x-uniprot-release")
                .or_else(|| response.headers().get("interpro-version"))
                .and_then(|value| value.to_str().ok())
                .filter(|value| value.len() <= 128)
                .map(str::to_owned);
            let mut stream = response.into_body();
            let mut body = Vec::new();
            while let Some(frame) = stream.frame().await {
                let frame = frame.map_err(network_error)?;
                if let Ok(chunk) = frame.into_data() {
                    if chunk.len() > limit - body.len() {
                        return Err(Error::Limit);
                    }
                    body.extend_from_slice(&chunk);
                }
            }
            if body.is_empty() {
                return Err(Error::Data("The download is empty."));
            }
            return Ok(Response {
                provenance: Provenance {
                    url: url.into(),
                    release,
                    retrieved_at_unix: unix_time(),
                    sha256: digest(&body),
                },
                body,
            });
        }
        Err(Error::Address)
    }
}

pub(crate) fn public_url(address: &str) -> Result<Url, Error> {
    let url = Url::parse(address).map_err(|_| Error::Address)?;
    if url.scheme() != "https"
        || url.port().is_some()
        || !url.username().is_empty()
        || url.password().is_some()
        || url.fragment().is_some()
        || !matches!(
            url.host_str(),
            Some(
                "rest.uniprot.org"
                    | "rest.ensembl.org"
                    | "alphafold.ebi.ac.uk"
                    | "files.rcsb.org"
                    | "www.ebi.ac.uk"
            )
        )
    {
        return Err(Error::Address);
    }
    Ok(url)
}

pub(crate) fn check_cancel(cancel: &AtomicBool) -> Result<(), Error> {
    if cancel.load(Ordering::Relaxed) {
        return Err(Error::Canceled);
    }
    Ok(())
}

async fn wait_for_cancel(cancel: &AtomicBool) {
    while !cancel.load(Ordering::Relaxed) {
        time::sleep(Duration::from_millis(100)).await;
    }
}

fn network_error(error: impl std::error::Error) -> Error {
    let mut message = error.to_string();
    if let Some(cause) = error.source() {
        message.push_str(": ");
        message.push_str(&cause.to_string());
    }
    Error::Network(message)
}

pub(crate) fn digest(bytes: &[u8]) -> String {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    let mut result = String::with_capacity(64);
    for byte in Sha256::digest(bytes) {
        result.push(DIGITS[(byte >> 4) as usize] as char);
        result.push(DIGITS[(byte & 15) as usize] as char);
    }
    result
}

pub(crate) fn unix_time() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs()
}

fn read_cache(path: &Path, limit: usize) -> Result<Response, Error> {
    let mut reader = BufReader::new(File::open(path)?);
    let mut header = Vec::new();
    reader
        .by_ref()
        .take(CACHE_HEADER_LIMIT)
        .read_until(b'\n', &mut header)?;
    if header.last() != Some(&b'\n') {
        return Err(Error::Data("The cache header is incomplete."));
    }
    let provenance: Provenance = serde_json::from_slice(&header)?;
    public_url(&provenance.url)?;
    let mut body = Vec::new();
    reader.take(limit as u64 + 1).read_to_end(&mut body)?;
    if body.len() > limit {
        return Err(Error::Limit);
    }
    if body.is_empty() || provenance.sha256 != digest(&body) {
        return Err(Error::Data("The cached file does not match its checksum."));
    }
    Ok(Response { body, provenance })
}

fn write_cache(path: &Path, response: &Response) -> Result<(), Error> {
    let directory = path
        .parent()
        .ok_or(Error::Data("The cache has no directory."))?;
    fs::create_dir_all(directory)?;
    make_cache_space(directory, response.body.len() as u64 + CACHE_HEADER_LIMIT)?;
    let mut file = tempfile::NamedTempFile::new_in(directory)?;
    serde_json::to_writer(&mut file, &response.provenance)?;
    file.write_all(b"\n")?;
    file.write_all(&response.body)?;
    file.persist(path).map_err(|error| error.error)?;
    Ok(())
}

fn make_cache_space(directory: &Path, required: u64) -> io::Result<()> {
    let mut usage = 0u64;
    let mut entries = Vec::new();
    for entry in fs::read_dir(directory)?.flatten() {
        let name = entry.file_name();
        let name = name.as_encoded_bytes();
        if name.len() != 64 || !name.iter().all(u8::is_ascii_hexdigit) {
            continue;
        }
        if let Ok(metadata) = entry.metadata()
            && metadata.is_file()
        {
            let size = metadata.len();
            usage = usage.saturating_add(size);
            entries.push((
                metadata.modified().unwrap_or(UNIX_EPOCH),
                entry.path(),
                size,
            ));
        }
    }
    entries.sort_unstable_by_key(|(modified, _, _)| *modified);
    for (_, path, size) in entries {
        if usage.saturating_add(required) <= CACHE_SIZE_LIMIT {
            return Ok(());
        }
        if fs::remove_file(path).is_ok() {
            usage -= size;
        }
    }
    if usage.saturating_add(required) > CACHE_SIZE_LIMIT {
        return Err(io::Error::other("The reference cache is full."));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accepts_https_only_on_reference_hosts() {
        assert!(public_url("https://rest.uniprot.org/uniprotkb/P00001.json").is_ok());
        for address in [
            "http://rest.uniprot.org/",
            "https://rest.uniprot.org.example.test/",
            "https://user:pass@rest.uniprot.org/",
            "https://rest.uniprot.org:8080/",
            "https://127.0.0.1/",
        ] {
            assert!(matches!(public_url(address), Err(Error::Address)));
        }
    }

    #[test]
    fn cache_bounds_and_checks_content() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("entry");
        let mut provenance = crate::tests::provenance();
        let data = b"reference";
        provenance.sha256 = digest(data);
        let response = Response {
            body: data.to_vec(),
            provenance,
        };
        write_cache(&path, &response).unwrap();
        assert_eq!(read_cache(&path, data.len()).unwrap().body, data);
        assert!(matches!(
            read_cache(&path, data.len() - 1),
            Err(Error::Limit)
        ));
        let mut file = File::options().append(true).open(&path).unwrap();
        file.write_all(b"tamper").unwrap();
        assert!(matches!(
            read_cache(&path, data.len() + 6),
            Err(Error::Data(_))
        ));
    }
}
