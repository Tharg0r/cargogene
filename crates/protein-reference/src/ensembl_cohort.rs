//! Keep Ensembl records and their derived coordinates in one data release.

use crate::transport::{Accept, CACHE_LIFETIME, Response, Transport, check_cancel, unix_time};
use crate::{Client, ENSEMBL, Error, METADATA_LIMIT, Provenance};
use serde::{Deserialize, de::DeserializeOwned};
use std::{
    cell::{Cell, RefCell},
    sync::atomic::AtomicBool,
    time::Duration,
};

const RELEASE_ADDRESS: &str = "https://rest.ensembl.org/info/data";
const RELEASE_LIMIT: usize = 4096;
const RELEASE_TIMEOUT: Duration = Duration::from_secs(8);
const MAX_STAGED_BYTES: usize = 64 * 1024 * 1024;

pub(crate) struct EnsemblCohort<'a> {
    transport: &'a Transport,
    cancel: &'a AtomicBool,
    release: String,
    scope: String,
    online: bool,
    incomplete: Cell<bool>,
    pending: RefCell<Pending>,
}

#[derive(Default)]
struct Pending {
    bytes: usize,
    entries: Vec<(String, Response)>,
}

impl Client {
    pub(crate) fn with_ensembl_cohort<T>(
        &self,
        key: &str,
        expected_release: Option<&str>,
        cancel: &AtomicBool,
        read: impl Fn(&EnsemblCohort<'_>) -> Result<T, Error>,
    ) -> Result<T, Error> {
        check_cancel(cancel)?;
        let pointer = format!("ensembl-operation:{key}");
        let cached = self
            .transport
            .read_scoped(&pointer, RELEASE_ADDRESS, RELEASE_LIMIT)
            .and_then(|response| {
                let release = release_number(&response).ok()?;
                if expected_release.is_some_and(|expected| expected != release) {
                    return None;
                }
                Some((release, response.provenance.retrieved_at_unix))
            });
        let mut fallback = None;
        if let Some((release, retrieved_at)) = &cached
            && unix_time().saturating_sub(*retrieved_at) < CACHE_LIFETIME.as_secs()
        {
            let cohort = EnsemblCohort::new(&self.transport, cancel, release.clone(), false);
            let value = read(&cohort);
            if !cohort.incomplete.get() || matches!(value, Err(Error::Canceled)) {
                return value;
            }
            fallback = Some(value);
        }
        let first = fresh_release(&self.transport, cancel);
        let (release, mut marker) = match first {
            Ok(value) => value,
            Err(error @ (Error::Network(_) | Error::Timeout | Error::Status(429 | 500..=599))) => {
                if let Some(value) = fallback {
                    return value;
                }
                let Some((release, _)) = cached else {
                    return Err(error);
                };
                let cohort = EnsemblCohort::new(&self.transport, cancel, release, false);
                return read(&cohort);
            }
            Err(error) => return Err(error),
        };
        if expected_release.is_some_and(|expected| expected != release) {
            return fall_back_to_verified_cohort(
                fallback,
                cached,
                &self.transport,
                cancel,
                read,
                Error::ReleaseChanged,
            );
        }
        let cohort = EnsemblCohort::new(&self.transport, cancel, release.clone(), true);
        let value = read(&cohort)?;
        let scope = cohort.scope.clone();
        let pending = cohort.pending.into_inner();
        if !pending.entries.is_empty() {
            let (confirmed, latest) = match fresh_release(&self.transport, cancel) {
                Ok(value) => value,
                Err(Error::Canceled) => return Err(Error::Canceled),
                Err(error) => {
                    return fall_back_to_verified_cohort(
                        fallback,
                        cached,
                        &self.transport,
                        cancel,
                        read,
                        error,
                    );
                }
            };
            if confirmed != release {
                return fall_back_to_verified_cohort(
                    fallback,
                    cached,
                    &self.transport,
                    cancel,
                    read,
                    Error::ReleaseChanged,
                );
            }
            marker = latest;
        }
        check_cancel(cancel)?;
        let mut saved = true;
        for (address, response) in pending.entries {
            saved &= self.transport.store_scoped(&scope, &address, &response);
        }
        if saved {
            let _ = self
                .transport
                .store_scoped(&pointer, RELEASE_ADDRESS, &marker);
        }
        Ok(value)
    }
}

fn fall_back_to_verified_cohort<T>(
    fallback: Option<Result<T, Error>>,
    cached: Option<(String, u64)>,
    transport: &Transport,
    cancel: &AtomicBool,
    read: impl Fn(&EnsemblCohort<'_>) -> Result<T, Error>,
    error: Error,
) -> Result<T, Error> {
    if let Some(Ok(value)) = fallback {
        return Ok(value);
    }
    if let Some((release, _)) = cached {
        let cohort = EnsemblCohort::new(transport, cancel, release, false);
        match read(&cohort) {
            Ok(value) => return Ok(value),
            Err(Error::Canceled) => return Err(Error::Canceled),
            Err(_) => (),
        }
    }
    Err(error)
}

impl<'a> EnsemblCohort<'a> {
    fn new(
        transport: &'a Transport,
        cancel: &'a AtomicBool,
        release: String,
        online: bool,
    ) -> Self {
        let scope = format!("ensembl-release:{release}");
        Self {
            transport,
            cancel,
            release,
            scope,
            online,
            incomplete: Cell::new(false),
            pending: RefCell::new(Pending::default()),
        }
    }

    pub(crate) fn json<T: DeserializeOwned>(&self, path: &str) -> Result<(T, Provenance), Error> {
        check_cancel(self.cancel)?;
        let address = format!("{ENSEMBL}{path}");
        if let Some(response) = self
            .transport
            .read_scoped(&self.scope, &address, METADATA_LIMIT)
            && response.provenance.release.as_deref() == Some(&self.release)
        {
            let parsed = serde_json::from_slice(&response.body)?;
            return Ok((parsed, response.provenance));
        }
        if !self.online {
            self.incomplete.set(true);
            return Err(Error::OfflineMiss);
        }
        let mut response = self.transport.download_fresh(
            &address,
            Accept::Json,
            METADATA_LIMIT,
            None,
            self.cancel,
        )?;
        let parsed = serde_json::from_slice(&response.body)?;
        response.provenance.release = Some(self.release.clone());
        let provenance = response.provenance.clone();
        let mut pending = self.pending.borrow_mut();
        if response.body.len() > MAX_STAGED_BYTES - pending.bytes {
            return Err(Error::Limit);
        }
        pending.bytes += response.body.len();
        pending.entries.push((address, response));
        Ok((parsed, provenance))
    }
}

#[derive(Deserialize)]
struct RawRelease {
    releases: Vec<u32>,
}

fn release_number(response: &Response) -> Result<String, Error> {
    let release: RawRelease = serde_json::from_slice(&response.body)?;
    if let [version] = release.releases.as_slice()
        && *version > 0
    {
        return Ok(version.to_string());
    }
    Err(Error::Data("Ensembl did not identify one data release."))
}

fn fresh_release(transport: &Transport, cancel: &AtomicBool) -> Result<(String, Response), Error> {
    let mut response = transport.download_fresh(
        RELEASE_ADDRESS,
        Accept::Json,
        RELEASE_LIMIT,
        Some(RELEASE_TIMEOUT),
        cancel,
    )?;
    let release = release_number(&response)?;
    response.provenance.release = Some(release.clone());
    Ok((release, response))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::transport::digest;
    use serde_json::Value;

    fn response(path: &str, release: &str, body: &[u8]) -> Response {
        Response {
            body: body.to_vec(),
            provenance: Provenance {
                url: format!("{ENSEMBL}{path}"),
                release: Some(release.to_owned()),
                retrieved_at_unix: unix_time(),
                sha256: digest(body),
            },
        }
    }

    #[test]
    fn cached_ensembl_resources_never_cross_release_cohorts() {
        let directory = tempfile::tempdir().unwrap();
        let transport = Transport::new(directory.path().to_path_buf()).unwrap();
        let sequence = "/sequence/id/ENSP01?type=protein";
        let features = "/overlap/translation/ENSP01?feature=protein_feature";
        let store = |path, release, body| {
            assert!(transport.store_scoped(
                &format!("ensembl-release:{release}"),
                &format!("{ENSEMBL}{path}"),
                &response(path, release, body),
            ));
        };
        store(sequence, "115", br#"{"seq":"MAWA"}"#);
        store(sequence, "116", br#"{"seq":"MADA"}"#);
        store(features, "116", br#"[{"start":1,"end":4}]"#);
        let cancel = AtomicBool::new(false);
        let old = EnsemblCohort::new(&transport, &cancel, "115".to_owned(), false);
        let (old_sequence, source): (Value, _) = old.json(sequence).unwrap();
        assert_eq!(old_sequence["seq"], "MAWA");
        assert_eq!(source.release.as_deref(), Some("115"));
        assert!(matches!(
            old.json::<Value>(features),
            Err(Error::OfflineMiss)
        ));
        let current = EnsemblCohort::new(&transport, &cancel, "116".to_owned(), false);
        let (current_sequence, _): (Value, _) = current.json(sequence).unwrap();
        assert_eq!(current_sequence["seq"], "MADA");
        let (current_features, source): (Value, _) = current.json(features).unwrap();
        assert_eq!(current_features[0]["end"], 4);
        assert_eq!(source.release.as_deref(), Some("116"));
        assert!(!current.incomplete.get());
    }
}
