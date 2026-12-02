//! Translate local INSDC coding features and map their codons.

use cargogene_import::{Annotation, Document, Entry, Format, Molecule};
use cargogene_protein::{ProteinRecord, ProteinSequence, ResidueIndex, SourceReference};
use gb_io::seq::{After, Before, Location};
use std::{
    collections::HashMap,
    io,
    ops::Range,
    sync::atomic::{AtomicBool, Ordering},
};

const MAX_RECORD_BASES: usize = 32 * 1024 * 1024;
const MAX_TRANSLATED_BASES: usize = 6 * 1024 * 1024;
const MAX_PRODUCTS: usize = 32_768;
const MAX_LOCATION_DEPTH: usize = 32;
const GENETIC_CODE_RELEASE: &str = "NCBI gc.prt 4.6";

pub struct CdsProduct {
    pub source_record: String,
    pub feature_index: usize,
    pub location: String,
    pub product: Option<String>,
    pub protein_id: Option<String>,
    pub result: Result<Translation, String>,
}

#[derive(Debug)]
pub struct Translation {
    pub record: ProteinRecord,
    pub coding: Vec<u8>,
    pub codons: Vec<CodonMapping>,
    pub codon_start: u8,
    pub genetic_code: u8,
    pub genetic_code_release: &'static str,
    pub source_revision: [u8; 32],
    pub deposited_translation: Option<Vec<u8>>,
    pub warnings: Vec<String>,
    residue_to_codon: Vec<usize>,
}

impl Translation {
    pub fn codon_at(&self, residue: ResidueIndex) -> Option<&CodonMapping> {
        let index = *self.residue_to_codon.get(residue.offset())?;
        self.codons.get(index)
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    fn opposite(self) -> Self {
        match self {
            Self::Forward => Self::Reverse,
            Self::Reverse => Self::Forward,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct GenomicBase {
    pub position: usize,
    pub strand: Strand,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CodonMapping {
    pub offset: usize,
    pub source: [Option<GenomicBase>; 3],
    pub amino_acid: u8,
    pub residue: Option<ResidueIndex>,
}

pub fn read_coding_sequences(
    document: &Document,
    cancel: &AtomicBool,
) -> io::Result<Vec<CdsProduct>> {
    if !matches!(document.format, Format::GenBank | Format::Embl) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Open a GenBank or EMBL file with coding features.",
        ));
    }
    let mut products = Vec::new();
    let mut source = None;
    let mut remaining = MAX_TRANSLATED_BASES;
    document.visit(cancel, |entry| {
        match entry {
            Entry::AnnotatedHeader(header) => {
                source = (header.molecule != Some(Molecule::Protein)).then(Vec::new);
            }
            Entry::AnnotatedSymbols(chunk) => {
                if let Some(source) = &mut source {
                    if chunk.len() > MAX_RECORD_BASES - source.len() {
                        return Err(limit_error("The nucleotide record exceeds 32 MiB."));
                    }
                    source.extend(chunk);
                }
            }
            Entry::AnnotatedSequence(record) => {
                let Some(source) = source.take() else {
                    return Ok(());
                };
                let rna = source.iter().any(|byte| byte.eq_ignore_ascii_case(&b'U'))
                    && !source.iter().any(|byte| byte.eq_ignore_ascii_case(&b'T'));
                for (feature_index, feature) in record
                    .features
                    .iter()
                    .enumerate()
                    .filter(|(_, feature)| feature.kind.eq_ignore_ascii_case("CDS"))
                {
                    check_cancel(cancel)?;
                    if products.len() >= MAX_PRODUCTS {
                        return Err(limit_error("The file contains too many coding features."));
                    }
                    let product = named_qualifier(feature, "product");
                    let protein_id = named_qualifier(feature, "protein_id");
                    let name = product
                        .clone()
                        .or_else(|| protein_id.clone())
                        .unwrap_or_else(|| {
                            format!("{} CDS {}", record.header.identifier, feature_index + 1)
                        });
                    let input = TranslationInput {
                        feature,
                        source: &source,
                        rna,
                        name,
                        protein_id: protein_id.clone(),
                        source_record: &record.header.identifier,
                        revision: document.revision,
                    };
                    let result = translate(input, &mut remaining, cancel);
                    check_cancel(cancel)?;
                    products.push(CdsProduct {
                        source_record: record.header.identifier.clone(),
                        feature_index,
                        location: feature.location.clone(),
                        product,
                        protein_id,
                        result,
                    });
                }
            }
            _ => {}
        }
        Ok(())
    })?;
    Ok(products)
}

struct TranslationInput<'a> {
    feature: &'a Annotation,
    source: &'a [u8],
    rna: bool,
    name: String,
    protein_id: Option<String>,
    source_record: &'a str,
    revision: [u8; 32],
}

fn translate(
    input: TranslationInput<'_>,
    remaining: &mut usize,
    cancel: &AtomicBool,
) -> Result<Translation, String> {
    let feature = input.feature;
    if feature
        .qualifiers
        .iter()
        .any(|qualifier| matches!(qualifier.key.as_str(), "pseudo" | "pseudogene"))
    {
        return Err("The coding feature is marked as a pseudogene.".into());
    }
    if input.source.is_empty() {
        return Err("The record has no local nucleotide sequence.".into());
    }
    let location = feature
        .parsed_location
        .as_ref()
        .ok_or("The coding location is not valid.")?;
    let segments = segments(location, input.source.len())?;
    let Some(first) = segments.first() else {
        return Err("The coding location is empty.".into());
    };
    let Some(last) = segments.last() else {
        return Err("The coding location is empty.".into());
    };
    if segments.iter().skip(1).any(|segment| segment.partial_start)
        || segments
            .iter()
            .rev()
            .skip(1)
            .any(|segment| segment.partial_end)
    {
        return Err("The coding location has an uncertain internal boundary.".into());
    }
    let codon_start = number_qualifier(feature, "codon_start", 1)?;
    if !(1..=3).contains(&codon_start) {
        return Err("The codon start must be 1, 2, or 3.".into());
    }
    let genetic_code = number_qualifier(feature, "transl_table", 1)?;
    let table = GENETIC_CODES
        .iter()
        .find(|table| table.id == genetic_code)
        .ok_or_else(|| format!("Genetic code table {genetic_code} is unavailable."))?;
    let total = segments
        .iter()
        .try_fold(0usize, |total, segment| {
            total.checked_add(segment.range.len())
        })
        .ok_or("The coding length exceeds the limit.")?;
    if total > *remaining {
        return Err("The translated data exceeds the limit for one file.".into());
    }
    let offset = usize::from(codon_start - 1);
    if total <= offset {
        return Err("The coding location contains no complete codon.".into());
    }
    *remaining -= total;
    let mut exception_table = exceptions(feature, input.source.len())?;
    let mut coding = Vec::with_capacity(total - offset);
    let mut codons = Vec::with_capacity((total - offset).div_ceil(3));
    let mut residue_count = 0;
    let mut warnings = Vec::new();
    let mut ambiguous_count = 0usize;
    let mut positions = segments
        .iter()
        .flat_map(|segment| segment.bases())
        .skip(offset)
        .peekable();
    let mut terminal_stop = false;
    let mut trailing_bases = 0usize;
    while let Some(base) = positions.next() {
        if coding.len().is_multiple_of(3 * 1024) && cancel.load(Ordering::Relaxed) {
            return Err("The translation was canceled.".into());
        }
        let source = [Some(base), positions.next(), positions.next()];
        let start = coding.len();
        for base in source.iter().flatten() {
            let raw = input.source[base.position].to_ascii_uppercase();
            if nucleotide(raw) == 0 {
                return Err(format!(
                    "Position {} has an invalid nucleotide.",
                    base.position + 1
                ));
            }
            coding.push(if base.strand == Strand::Reverse {
                complement(raw, input.rna)
            } else {
                raw
            });
        }
        let at_end = positions.peek().is_none();
        let exception = exception_table.remove(&source);
        let amino_acid = match (exception, <&[u8; 3]>::try_from(&coding[start..])) {
            (Some(amino_acid), _) => amino_acid,
            (None, Ok(codon)) => translate_codon(
                codon,
                table,
                at_end && !last.partial_end,
                start == 0 && !first.partial_start && codon_start == 1,
            ),
            (None, Err(_)) => {
                trailing_bases = coding.len() - start;
                break;
            }
        };
        let residue = if amino_acid == b'*' {
            terminal_stop = at_end;
            None
        } else {
            let residue = ResidueIndex::new(residue_count);
            residue_count += 1;
            if matches!(amino_acid, b'B' | b'J' | b'X' | b'Z') {
                ambiguous_count += 1;
            }
            Some(residue)
        };
        codons.push(CodonMapping {
            offset: start,
            source,
            amino_acid,
            residue,
        });
    }
    if !exception_table.is_empty() {
        return Err("A translation exception does not match an in-frame codon.".into());
    }
    if codons.is_empty() {
        return Err("The coding location contains no complete codon.".into());
    }
    if trailing_bases > 0 {
        warnings.push(format!(
            "The last {trailing_bases} coding bases do not form a complete codon."
        ));
    }
    if !terminal_stop && !last.partial_end {
        warnings.push("The coding feature has no terminal stop codon.".into());
    }
    if codons
        .iter()
        .take(codons.len().saturating_sub(usize::from(terminal_stop)))
        .any(|codon| codon.amino_acid == b'*')
    {
        warnings.push("The coding feature contains an internal stop codon.".into());
    }
    if ambiguous_count > 0 {
        warnings.push(format!(
            "The translation contains {ambiguous_count} ambiguous residue codes."
        ));
    }
    if feature.qualifiers.iter().any(|qualifier| {
        matches!(
            qualifier.key.as_str(),
            "exception" | "ribosomal_slippage" | "trans_splicing"
        )
    }) {
        warnings.push("The source reports exceptional translation or splicing.".into());
    }
    let computed: Vec<_> = codons
        .iter()
        .take(codons.len() - usize::from(terminal_stop))
        .map(|mapping| mapping.amino_acid)
        .collect();
    let deposited_translation = single_qualifier(feature, "translation")?.map(|value| {
        value
            .bytes()
            .filter(|byte| !byte.is_ascii_whitespace())
            .collect::<Vec<_>>()
    });
    let chosen = if let Some(deposited) = &deposited_translation {
        if strip_terminal_stop(deposited).eq_ignore_ascii_case(&computed) {
            deposited.clone()
        } else {
            warnings.push("The deposited translation differs from the computed translation. The residue map is unavailable.".into());
            for codon in &mut codons {
                codon.residue = None;
            }
            deposited.clone()
        }
    } else {
        computed
    };
    let sequence = ProteinSequence::new(chosen).map_err(|error| error.to_string())?;
    if sequence.is_empty() {
        return Err("The coding feature yields no amino acid residues.".into());
    }
    let mut record = ProteinRecord::new(input.name, sequence);
    record.accession = input.protein_id;
    record.description = Some(format!("CDS from {}", input.source_record));
    record.source = Some(SourceReference {
        database: "INSDC".into(),
        accession: input.source_record.to_owned(),
        release: None,
        url: None,
    });
    let residue_to_codon = codons
        .iter()
        .enumerate()
        .filter_map(|(index, codon)| codon.residue.map(|_| index))
        .collect();
    Ok(Translation {
        record,
        coding,
        codons,
        codon_start,
        genetic_code,
        genetic_code_release: GENETIC_CODE_RELEASE,
        source_revision: input.revision,
        deposited_translation,
        warnings,
        residue_to_codon,
    })
}

struct Segment {
    range: Range<usize>,
    strand: Strand,
    partial_start: bool,
    partial_end: bool,
}

impl Segment {
    fn bases(&self) -> impl Iterator<Item = GenomicBase> + '_ {
        (0..self.range.len()).map(|offset| {
            let position = match self.strand {
                Strand::Forward => self.range.start + offset,
                Strand::Reverse => self.range.end - offset - 1,
            };
            GenomicBase {
                position,
                strand: self.strand,
            }
        })
    }
}

fn segments(location: &Location, source_length: usize) -> Result<Vec<Segment>, String> {
    let mut output = Vec::new();
    collect_segments(location, source_length, Strand::Forward, 0, &mut output)?;
    Ok(output)
}

fn collect_segments(
    location: &Location,
    source_length: usize,
    strand: Strand,
    depth: usize,
    output: &mut Vec<Segment>,
) -> Result<(), String> {
    if depth > MAX_LOCATION_DEPTH {
        return Err("The coding location is nested too deeply.".into());
    }
    match location {
        Location::Range((start, Before(before)), (end, After(after))) => {
            let start = usize::try_from(*start)
                .map_err(|_| "The coding location is outside the nucleotide record.")?;
            let end = usize::try_from(*end)
                .map_err(|_| "The coding location is outside the nucleotide record.")?;
            if start >= end || end > source_length {
                return Err("The coding location is outside the nucleotide record.".into());
            }
            let (partial_start, partial_end) = match strand {
                Strand::Forward => (*before, *after),
                Strand::Reverse => (*after, *before),
            };
            output.push(Segment {
                range: start..end,
                strand,
                partial_start,
                partial_end,
            });
            Ok(())
        }
        Location::Complement(inner) => {
            collect_segments(inner, source_length, strand.opposite(), depth + 1, output)
        }
        Location::Join(parts) => {
            if parts.is_empty() {
                return Err("The coding location has an empty join.".into());
            }
            for index in 0..parts.len() {
                let part = match strand {
                    Strand::Forward => &parts[index],
                    Strand::Reverse => &parts[parts.len() - 1 - index],
                };
                collect_segments(part, source_length, strand, depth + 1, output)?;
            }
            Ok(())
        }
        Location::External(_, _) => Err("The coding location refers to another sequence.".into()),
        Location::Order(_)
        | Location::Bond(_)
        | Location::OneOf(_)
        | Location::Between(_, _)
        | Location::Gap(_) => {
            Err("The coding location does not give a single joined sequence.".into())
        }
    }
}

fn quote(value: &str) -> &str {
    let value = value.trim();
    value
        .strip_prefix('"')
        .and_then(|value| value.strip_suffix('"'))
        .unwrap_or(value)
}

fn named_qualifier(feature: &Annotation, name: &str) -> Option<String> {
    feature
        .qualifiers
        .iter()
        .find(|qualifier| qualifier.key == name)
        .and_then(|qualifier| qualifier.value.as_deref())
        .map(|value| {
            quote(value)
                .split_whitespace()
                .collect::<Vec<_>>()
                .join(" ")
        })
        .filter(|value| !value.is_empty())
}

fn single_qualifier<'a>(feature: &'a Annotation, name: &str) -> Result<Option<&'a str>, String> {
    let mut values = feature
        .qualifiers
        .iter()
        .filter(|qualifier| qualifier.key == name);
    let first = values.next();
    if values.next().is_some() {
        return Err(format!(
            "The coding feature has more than one /{name} qualifier."
        ));
    }
    match first {
        None => Ok(None),
        Some(value) => value
            .value
            .as_deref()
            .map(quote)
            .map(Some)
            .ok_or_else(|| format!("The /{name} qualifier has no value.")),
    }
}

fn number_qualifier(feature: &Annotation, label: &str, default: u8) -> Result<u8, String> {
    single_qualifier(feature, label)?.map_or(Ok(default), |value| {
        value
            .trim()
            .parse()
            .map_err(|_| format!("The /{label} qualifier is invalid."))
    })
}

fn strip_terminal_stop(sequence: &[u8]) -> &[u8] {
    sequence.strip_suffix(b"*").unwrap_or(sequence)
}

fn exceptions(
    feature: &Annotation,
    source_length: usize,
) -> Result<HashMap<[Option<GenomicBase>; 3], u8>, String> {
    let mut output = HashMap::new();
    for qualifier in feature
        .qualifiers
        .iter()
        .filter(|qualifier| qualifier.key == "transl_except")
    {
        let raw = qualifier
            .value
            .as_deref()
            .map(quote)
            .ok_or("The /transl_except qualifier has no value.")?;
        if raw.len() > 1024 {
            return Err("The translation exception exceeds the location size limit.".into());
        }
        let compact: String = raw
            .chars()
            .filter(|character| !character.is_whitespace())
            .collect();
        let (position, amino_acid) = compact
            .strip_prefix("(pos:")
            .and_then(|value| value.strip_suffix(')'))
            .and_then(|value| value.rsplit_once(",aa:"))
            .ok_or("The /transl_except qualifier is invalid.")?;
        validate_location_depth(position)?;
        let location = Location::from_gb_format(position)
            .map_err(|_| "The translation exception location is invalid.")?;
        let segments = segments(&location, source_length)?;
        let mut positions = segments.iter().flat_map(|segment| segment.bases());
        let source = [positions.next(), positions.next(), positions.next()];
        let amino_acid = exception_amino_acid(amino_acid)
            .ok_or("The translation exception uses an unknown amino acid.")?;
        if positions.next().is_some()
            || source[0].is_none()
            || (source[2].is_none() && amino_acid != b'*')
        {
            return Err("The translation exception does not describe one codon.".into());
        }
        if output.insert(source, amino_acid).is_some() {
            return Err("The coding feature has duplicate translation exceptions.".into());
        }
    }
    Ok(output)
}

fn validate_location_depth(location: &str) -> Result<(), String> {
    let mut depth = 0usize;
    for byte in location.bytes() {
        match byte {
            b'(' => depth += 1,
            b')' => {
                depth = depth
                    .checked_sub(1)
                    .ok_or("The translation exception location is invalid.")?
            }
            _ => {}
        }
        if depth > MAX_LOCATION_DEPTH {
            return Err("The translation exception location is nested too deeply.".into());
        }
    }
    if depth != 0 {
        return Err("The translation exception location is invalid.".into());
    }
    Ok(())
}

fn exception_amino_acid(name: &str) -> Option<u8> {
    Some(match name.to_ascii_uppercase().as_str() {
        "ALA" => b'A',
        "ARG" => b'R',
        "ASN" => b'N',
        "ASP" => b'D',
        "CYS" => b'C',
        "GLU" => b'E',
        "GLN" => b'Q',
        "GLY" => b'G',
        "HIS" => b'H',
        "ILE" => b'I',
        "LEU" => b'L',
        "LYS" => b'K',
        "MET" => b'M',
        "PHE" => b'F',
        "PRO" => b'P',
        "SER" => b'S',
        "THR" => b'T',
        "TRP" => b'W',
        "TYR" => b'Y',
        "VAL" => b'V',
        "SEC" => b'U',
        "PYL" => b'O',
        "ASX" => b'B',
        "GLX" => b'Z',
        "XLE" => b'J',
        "OTHER" => b'X',
        "TERM" => b'*',
        _ => return None,
    })
}

fn complement(base: u8, rna: bool) -> u8 {
    match base {
        b'A' if rna => b'U',
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        _ => base,
    }
}

// The four low bits follow the NCBI base order T, C, A, G.
fn nucleotide(base: u8) -> u8 {
    match base {
        b'T' | b'U' => 1,
        b'C' => 2,
        b'A' => 4,
        b'G' => 8,
        b'Y' => 3,
        b'W' => 5,
        b'M' => 6,
        b'K' => 9,
        b'S' => 10,
        b'R' => 12,
        b'H' => 7,
        b'B' => 11,
        b'D' => 13,
        b'V' => 14,
        b'N' | b'?' => 15,
        _ => 0,
    }
}

fn translate_codon(codon: &[u8; 3], table: &GeneticCode, at_end: bool, at_start: bool) -> u8 {
    let [first, second, third] = codon.map(nucleotide);
    let mut possibilities = 0u32;
    for a in base_indices(first) {
        for b in base_indices(second) {
            for c in base_indices(third) {
                let index = 16 * a + 4 * b + c;
                let amino_acid = match table.starts[index] {
                    b'M' if at_start => b'M',
                    b'*' if at_end => b'*',
                    _ => table.residues[index],
                };
                possibilities |= amino_bit(amino_acid);
            }
        }
    }
    match possibilities {
        one if one.count_ones() == 1 => {
            let index = one.trailing_zeros() as u8;
            if index == 26 { b'*' } else { b'A' + index }
        }
        two if two == amino_bit(b'D') | amino_bit(b'N') => b'B',
        two if two == amino_bit(b'E') | amino_bit(b'Q') => b'Z',
        two if two == amino_bit(b'I') | amino_bit(b'L') => b'J',
        _ => b'X',
    }
}

fn base_indices(mask: u8) -> impl Iterator<Item = usize> {
    (0..4).filter(move |index| mask & (1 << index) != 0)
}

fn amino_bit(amino_acid: u8) -> u32 {
    if amino_acid == b'*' {
        1 << 26
    } else {
        1 << (amino_acid - b'A')
    }
}

fn check_cancel(cancel: &AtomicBool) -> io::Result<()> {
    if cancel.load(Ordering::Relaxed) {
        Err(io::Error::new(
            io::ErrorKind::Interrupted,
            "The translation was canceled.",
        ))
    } else {
        Ok(())
    }
}

fn limit_error(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

struct GeneticCode {
    id: u8,
    residues: &'static [u8; 64],
    starts: &'static [u8; 64],
}

// NCBI gc.prt version 4.6. https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt
const GENETIC_CODES: &[GeneticCode] = &[
    GeneticCode {
        id: 1,
        residues: b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"---M------**--*----M---------------M----------------------------",
    },
    GeneticCode {
        id: 2,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        starts: b"----------**--------------------MMMM----------**---M------------",
    },
    GeneticCode {
        id: 3,
        residues: b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------**----------------------MM---------------M------------",
    },
    GeneticCode {
        id: 4,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"--MM------**-------M------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 5,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        starts: b"---M------**--------------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 6,
        residues: b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 9,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        starts: b"----------**-----------------------M---------------M------------",
    },
    GeneticCode {
        id: 10,
        residues: b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------**-----------------------M----------------------------",
    },
    GeneticCode {
        id: 11,
        residues: b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"---M------**--*----M------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 12,
        residues: b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------**--*----M---------------M----------------------------",
    },
    GeneticCode {
        id: 13,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
        starts: b"---M------**----------------------MM---------------M------------",
    },
    GeneticCode {
        id: 14,
        residues: b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        starts: b"-----------*-----------------------M----------------------------",
    },
    GeneticCode {
        id: 15,
        residues: b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------*---*--------------------M----------------------------",
    },
    GeneticCode {
        id: 16,
        residues: b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------*---*--------------------M----------------------------",
    },
    GeneticCode {
        id: 21,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        starts: b"----------**-----------------------M---------------M------------",
    },
    GeneticCode {
        id: 22,
        residues: b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"------*---*---*--------------------M----------------------------",
    },
    GeneticCode {
        id: 23,
        residues: b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"--*-------**--*-----------------M--M---------------M------------",
    },
    GeneticCode {
        id: 24,
        residues: b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        starts: b"---M------**-------M---------------M---------------M------------",
    },
    GeneticCode {
        id: 25,
        residues: b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"---M------**-----------------------M---------------M------------",
    },
    GeneticCode {
        id: 26,
        residues: b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------**--*----M---------------M----------------------------",
    },
    GeneticCode {
        id: 27,
        residues: b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 28,
        residues: b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------**--*--------------------M----------------------------",
    },
    GeneticCode {
        id: 29,
        residues: b"FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 30,
        residues: b"FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 31,
        residues: b"FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"----------**-----------------------M----------------------------",
    },
    GeneticCode {
        id: 32,
        residues: b"FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: b"---M------*---*----M------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 33,
        residues: b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        starts: b"---M-------*-------M---------------M---------------M------------",
    },
];

#[cfg(test)]
mod tests {
    use super::*;

    fn product(sequence: &str, location: &str, qualifiers: &str) -> CdsProduct {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("demo.gb");
        let input = format!(
            "LOCUS       DEMO {} bp DNA linear\nFEATURES             Location/Qualifiers\n     CDS             {location}\n{qualifiers}ORIGIN\n        1 {sequence}\n//\n",
            sequence.len()
        );
        std::fs::write(&path, input).unwrap();
        let cancel = AtomicBool::new(false);
        let document =
            cargogene_import::import(&path, cargogene_import::Limits::default(), &cancel).unwrap();
        let mut products = read_coding_sequences(&document, &cancel).unwrap();
        assert_eq!(products.len(), 1);
        products.pop().unwrap()
    }

    #[test]
    fn maps_codons_across_reverse_join_boundaries() {
        let value = product("TTAGGAAAACCAT", "complement(join(1..5,10..13))", "");
        let translation = value.result.unwrap();
        assert_eq!(translation.record.sequence.symbols(), b"MA");
        assert_eq!(translation.coding, b"ATGGCCTAA");
        assert_eq!(
            translation.codons[1].source,
            [9, 4, 3].map(|position| Some(GenomicBase {
                position,
                strand: Strand::Reverse
            }))
        );
        assert!(translation.codons[2].residue.is_none());
    }

    #[test]
    fn applies_noncoding_prefix_and_genetic_code() {
        let value = product(
            "AGTGTGAAGA",
            "<1..10",
            "                     /codon_start=2\n                     /transl_table=2\n",
        );
        let translation = value.result.unwrap();
        assert_eq!(translation.codon_start, 2);
        assert_eq!(translation.genetic_code, 2);
        assert_eq!(translation.record.sequence.symbols(), b"VW");
        assert_eq!(translation.codons[0].source[0].unwrap().position, 1);
    }

    #[test]
    fn applies_exceptions_to_the_joined_codon_only() {
        let value = product(
            "TTAGGAAAACCAT",
            "complement(join(1..5,10..13))",
            "                     /transl_except=(pos:complement(join(4..5,10)),aa:Sec)\n                     /translation=\"MU\"\n",
        );
        let translation = value.result.unwrap();
        assert_eq!(translation.record.sequence.symbols(), b"MU");
        assert_eq!(translation.codons[1].residue, Some(ResidueIndex::new(1)));
        assert_eq!(
            translation.deposited_translation.as_deref(),
            Some(b"MU".as_slice())
        );
        let value = product(
            "ATGTGATAA",
            "1..9",
            "                     /transl_except=(pos:3..5,aa:Sec)\n",
        );
        assert!(value.result.unwrap_err().contains("in-frame"));
    }

    #[test]
    fn preserves_deposited_translation_without_a_false_map() {
        let value = product(
            "ATGGCCTAA",
            "1..9",
            "                     /translation=\"MQ\"\n",
        );
        let translation = value.result.unwrap();
        assert_eq!(translation.record.sequence.symbols(), b"MQ");
        assert!(
            translation
                .codons
                .iter()
                .all(|codon| codon.residue.is_none())
        );
        assert!(
            translation
                .warnings
                .iter()
                .any(|warning| warning.contains("residue map"))
        );
    }

    #[test]
    fn handles_a_partial_stop_and_an_unambiguous_degenerate_codon() {
        let value = product(
            "ATGGCNT",
            "1..7",
            "                     /transl_except=(pos:7,aa:TERM)\n",
        );
        let translation = value.result.unwrap();
        assert_eq!(translation.record.sequence.symbols(), b"MA");
        assert_eq!(
            translation.codons[2].source,
            [
                Some(GenomicBase {
                    position: 6,
                    strand: Strand::Forward
                }),
                None,
                None
            ]
        );
        assert!(translation.warnings.is_empty());
    }
}
