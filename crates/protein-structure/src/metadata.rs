//! Read secondary structure and model quality from source metadata.

use crate::{SecondaryStructure, amino_acid};
use mmcif_cif::{Block, Category};
use mmcif_model::ResidueRef;
use std::collections::{BTreeMap, HashMap, HashSet};

type Position = (i64, Option<char>);
type Spans = HashMap<String, Vec<Span>>;

struct Span {
    start: Position,
    end: Position,
    kind: SecondaryStructure,
}

#[derive(Default)]
pub(crate) struct Metadata {
    by_label: Spans,
    by_author: Spans,
    pdb_sequences: HashMap<String, Vec<u8>>,
    plddt: BTreeMap<(i32, String), HashMap<usize, f32>>,
}

impl Metadata {
    pub(crate) fn from_pdb(text: &str) -> Self {
        let mut metadata = Self::default();
        for line in text.lines() {
            match line.get(..6) {
                Some("HELIX ") => {
                    if let Some((chain, span)) =
                        pdb_span(line, 19, 21, 31, 33, SecondaryStructure::Helix)
                    {
                        metadata
                            .by_author
                            .entry(chain.to_owned())
                            .or_default()
                            .push(span);
                    }
                }
                Some("SHEET ") => {
                    if let Some((chain, span)) =
                        pdb_span(line, 21, 22, 32, 33, SecondaryStructure::Sheet)
                    {
                        metadata
                            .by_author
                            .entry(chain.to_owned())
                            .or_default()
                            .push(span);
                    }
                }
                Some("SEQRES") => {
                    if let (Some(chain), Some(residues)) = (line.get(11..12), line.get(19..)) {
                        metadata
                            .pdb_sequences
                            .entry(chain.trim().to_owned())
                            .or_default()
                            .extend(
                                residues
                                    .split_ascii_whitespace()
                                    .map(|name| amino_acid(name).unwrap_or(b'X')),
                            );
                    }
                }
                _ => {}
            }
        }
        sort_spans(&mut metadata.by_author);
        metadata
    }

    pub(crate) fn from_mmcif(block: &Block<'_>) -> Self {
        let mut metadata = Self::default();
        for (category, kind) in [
            ("struct_conf", SecondaryStructure::Helix),
            ("struct_sheet_range", SecondaryStructure::Sheet),
        ] {
            let Some(table) = block.category(category) else {
                continue;
            };
            for row in 0..table.row_count() {
                if kind == SecondaryStructure::Helix
                    && !value(&table, "conf_type_id", row).is_some_and(|id| id.starts_with("HELX"))
                {
                    continue;
                }
                if let Some((chain, span)) = cif_span(&table, row, kind) {
                    metadata
                        .by_label
                        .entry(chain.to_owned())
                        .or_default()
                        .push(span);
                }
            }
        }
        sort_spans(&mut metadata.by_label);
        if let (Some(definitions), Some(metrics)) = (
            block.category("ma_qa_metric"),
            block.category("ma_qa_metric_local"),
        ) {
            let ids: HashSet<_> = (0..definitions.row_count())
                .filter(|&row| {
                    let names = [
                        value(&definitions, "type", row),
                        value(&definitions, "name", row),
                    ];
                    names
                        .into_iter()
                        .flatten()
                        .any(|name| name.eq_ignore_ascii_case("plddt"))
                })
                .filter_map(|row| value(&definitions, "id", row))
                .collect();
            for row in 0..metrics.row_count() {
                if let Some((model, chain, residue, score)) = metric(&metrics, row, &ids) {
                    let scores = metadata.plddt.entry((model, chain.to_owned())).or_default();
                    // A second metric for the same position is ambiguous.
                    scores
                        .entry(residue)
                        .and_modify(|score| *score = f32::NAN)
                        .or_insert(score);
                }
            }
        }
        metadata
    }

    pub(crate) fn pdb_sequence(&self, chain: &str) -> Option<Vec<u8>> {
        self.pdb_sequences.get(chain).cloned()
    }

    pub(crate) fn plddt(&self, model: i32, chain: &str, residue: Option<usize>) -> Option<f32> {
        self.plddt
            .get(&(model, chain.to_owned()))?
            .get(&residue?)
            .copied()
            .filter(|score| score.is_finite())
    }

    pub(crate) fn secondary(
        &self,
        label: &str,
        author: &str,
        residue: ResidueRef<'_>,
    ) -> Option<SecondaryStructure> {
        let from_label = residue
            .label_seq()
            .and_then(|seq| find_span(self.by_label.get(label)?, (i64::from(seq.get()), None)));
        from_label.or_else(|| {
            find_span(
                self.by_author.get(author)?,
                (
                    i64::from(residue.auth_seq().get()),
                    residue.ins_code().get(),
                ),
            )
        })
    }
}

fn find_span(spans: &[Span], position: Position) -> Option<SecondaryStructure> {
    let index = spans
        .partition_point(|span| span.start <= position)
        .checked_sub(1)?;
    (position <= spans[index].end).then_some(spans[index].kind)
}

fn sort_spans(tracks: &mut Spans) {
    for spans in tracks.values_mut() {
        spans.sort_by_key(|span| span.start);
    }
}

fn value<'a>(table: &Category<'a>, name: &str, row: usize) -> Option<&'a str> {
    table.column(name)?.get(row)?.as_str()
}

fn cif_span<'a>(
    table: &Category<'a>,
    row: usize,
    kind: SecondaryStructure,
) -> Option<(&'a str, Span)> {
    let chain = value(table, "beg_label_asym_id", row)?;
    if chain != value(table, "end_label_asym_id", row)? {
        return None;
    }
    let start = (value(table, "beg_label_seq_id", row)?.parse().ok()?, None);
    let end = (value(table, "end_label_seq_id", row)?.parse().ok()?, None);
    (start <= end).then_some((chain, Span { start, end, kind }))
}

fn pdb_span(
    line: &str,
    first_chain: usize,
    first_position: usize,
    last_chain: usize,
    last_position: usize,
    kind: SecondaryStructure,
) -> Option<(&str, Span)> {
    let chain = line.get(first_chain..first_chain + 1)?.trim();
    if chain != line.get(last_chain..last_chain + 1)?.trim() {
        return None;
    }
    let position = |column| {
        let number = line.get(column..column + 4)?.trim().parse().ok()?;
        let insertion = line.get(column + 4..column + 5)?.trim().chars().next();
        Some((number, insertion))
    };
    let start = position(first_position)?;
    let end = position(last_position)?;
    (start <= end).then_some((chain, Span { start, end, kind }))
}

fn metric<'a>(
    table: &Category<'a>,
    row: usize,
    ids: &HashSet<&str>,
) -> Option<(i32, &'a str, usize, f32)> {
    if !ids.contains(value(table, "metric_id", row)?) {
        return None;
    }
    let score = value(table, "metric_value", row)?.parse().ok()?;
    let model = value(table, "model_id", row)?.parse().ok()?;
    let chain = value(table, "label_asym_id", row)?;
    let residue = value(table, "label_seq_id", row)?
        .parse::<usize>()
        .ok()?
        .checked_sub(1)?;
    (0.0..=100.0)
        .contains(&score)
        .then_some((model, chain, residue, score))
}
