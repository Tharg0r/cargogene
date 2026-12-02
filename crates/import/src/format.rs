use std::path::Path;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Format {
    Fasta,
    Fastq,
    GenBank,
    Embl,
    Csv,
    Tsv,
    Workbook,
    Abif,
    Scf,
    Newick,
    Nexus,
    Sam,
    Bam,
    Cram,
    Vcf,
    Bcf,
    Bed,
    Gff3,
    Gtf,
    BedGraph,
    Wig,
    BigWig,
}

impl Format {
    pub fn name(self) -> &'static str {
        match self {
            Self::Fasta => "FASTA",
            Self::Fastq => "FASTQ",
            Self::GenBank => "GenBank",
            Self::Embl => "EMBL",
            Self::Csv => "CSV",
            Self::Tsv => "TSV",
            Self::Workbook => "Spreadsheet",
            Self::Abif => "ABIF",
            Self::Scf => "SCF",
            Self::Newick => "Newick",
            Self::Nexus => "NEXUS",
            Self::Sam => "SAM",
            Self::Bam => "BAM",
            Self::Cram => "CRAM",
            Self::Vcf => "VCF",
            Self::Bcf => "BCF",
            Self::Bed => "BED",
            Self::Gff3 => "GFF3",
            Self::Gtf => "GTF",
            Self::BedGraph => "bedGraph",
            Self::Wig => "WIG",
            Self::BigWig => "bigWig",
        }
    }

    pub(crate) fn detect(path: &Path, prefix: &[u8]) -> Option<Self> {
        let name = path.file_name()?.to_string_lossy().to_ascii_lowercase();
        let name = name
            .strip_suffix(".gz")
            .or_else(|| name.strip_suffix(".bgz"))
            .or_else(|| name.strip_suffix(".bgzf"))
            .unwrap_or(&name);
        let suffix = name.rsplit_once('.').map(|(_, ext)| ext);
        let magic: &[(&[u8], Self)] = &[
            (b"BAM\x01", Self::Bam),
            (b"BCF\x02", Self::Bcf),
            (b"CRAM", Self::Cram),
            (b"ABIF", Self::Abif),
            (b".scf", Self::Scf),
            (&[0x26, 0xfc, 0x8f, 0x88], Self::BigWig),
            (&[0x88, 0x8f, 0xfc, 0x26], Self::BigWig),
        ];
        if let Some((_, format)) = magic.iter().find(|(magic, _)| prefix.starts_with(magic)) {
            return Some(*format);
        }
        let extension = suffix.and_then(|ext| {
            Some(match ext {
                "fa" | "fasta" | "fna" | "ffn" | "faa" | "frn" => Self::Fasta,
                "fq" | "fastq" => Self::Fastq,
                "gb" | "gbk" | "gbff" | "genbank" | "gp" | "gpff" | "genpept" => Self::GenBank,
                "embl" => Self::Embl,
                "csv" => Self::Csv,
                "tsv" | "tab" => Self::Tsv,
                "xls" | "xla" | "xlsx" | "xlsm" | "xlsb" | "xlam" | "ods" => Self::Workbook,
                "ab1" | "abi" | "abif" => Self::Abif,
                "scf" => Self::Scf,
                "nwk" | "newick" | "nhx" | "tree" | "tre" => Self::Newick,
                "nex" | "nexus" => Self::Nexus,
                "sam" => Self::Sam,
                "bam" => Self::Bam,
                "cram" => Self::Cram,
                "vcf" => Self::Vcf,
                "bcf" => Self::Bcf,
                "bed" => Self::Bed,
                "gff" | "gff3" => Self::Gff3,
                "gtf" => Self::Gtf,
                "bdg" | "bedgraph" => Self::BedGraph,
                "wig" | "wiggle" => Self::Wig,
                "bw" | "bigwig" => Self::BigWig,
                _ => return None,
            })
        });
        if extension.is_some() {
            return extension;
        }
        if prefix.starts_with(b"PK\x03\x04")
            || prefix.starts_with(&[0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1])
        {
            return Some(Self::Workbook);
        }
        let text = prefix.trim_ascii_start();
        if text.first() == Some(&b'>') {
            return Some(Self::Fasta);
        }
        if text
            .get(..6)
            .is_some_and(|s| s.eq_ignore_ascii_case(b"#NEXUS"))
        {
            return Some(Self::Nexus);
        }
        for (signature, format) in [
            (&b"LOCUS       "[..], Self::GenBank),
            (b"ID   ", Self::Embl),
            (b"##fileformat=VCF", Self::Vcf),
            (b"##gff-version 3", Self::Gff3),
            (b"@HD\t", Self::Sam),
            (b"@SQ\t", Self::Sam),
        ] {
            if text.starts_with(signature) {
                return Some(format);
            }
        }

        None
    }
}
