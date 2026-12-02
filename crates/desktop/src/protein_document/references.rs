use crate::{protein_lookup::reference_client, ui};
use cargogene_protein::ResidueRange;
use cargogene_protein_reference::{
    CrossReference, Database, EnsemblGeneTree, FeatureOverlay, GenomicSegment, ProteinHaplotype,
    ProteinHomolog, ProteinRecord, Provenance, TranscriptContext,
};
use gpui::{
    component::{
        ActiveTheme,
        input::{Input, InputEvent, InputState},
    },
    prelude::FluentBuilder,
    *,
};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

mod tree;
use tree::GeneTreeView;

const PAGE_SIZE: usize = 20;

pub(super) struct ReferenceView {
    record: Option<Arc<ProteinRecord>>,
    selection: Option<ResidueRange>,
    transcript: Option<Arc<TranscriptContext>>,
    mapped_selection: Option<(ResidueRange, Vec<GenomicSegment>, Provenance)>,
    haplotypes: Option<(Vec<ProteinHaplotype>, Provenance)>,
    homologs: Option<(Vec<ProteinHomolog>, Provenance)>,
    gene_tree: Option<GeneTreeView>,
    selected_haplotype: Option<usize>,
    selected_cross_reference: Option<usize>,
    pages: [usize; 4],
    cross_filter: Entity<InputState>,
    _filter_subscription: Subscription,
    cancel: Option<Arc<AtomicBool>>,
    status: Option<String>,
}

pub(super) enum ReferenceEvent {
    Open(Arc<ProteinRecord>),
    InterPro(Arc<ProteinRecord>, Arc<FeatureOverlay>),
    Compare(Arc<ProteinRecord>, Box<cargogene_protein::ProteinRecord>),
}

impl EventEmitter<ReferenceEvent> for ReferenceView {}

enum Request {
    Transcript,
    Genome(ResidueRange),
    Lookup(Database, String),
    CompareTranslation(String),
    InterPro(String),
    Haplotypes(Arc<TranscriptContext>),
    Homologs(Arc<TranscriptContext>),
    GeneTree(Arc<TranscriptContext>),
}

enum Output {
    Transcript(Arc<TranscriptContext>),
    Genome(ResidueRange, Vec<GenomicSegment>, Provenance),
    Translation(Box<ProteinRecord>),
    Comparison(Arc<ProteinRecord>, Box<ProteinRecord>),
    InterPro(Arc<ProteinRecord>, FeatureOverlay),
    Haplotypes(Vec<ProteinHaplotype>, Provenance),
    Homologs(Vec<ProteinHomolog>, Provenance),
    GeneTree(EnsemblGeneTree),
}

#[derive(Clone, Copy)]
enum Results {
    CrossReferences,
    Haplotypes,
    Homologs,
    GeneTree,
}

impl ReferenceView {
    pub fn new(
        record: Option<Arc<ProteinRecord>>,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        let cross_filter = cx.new(|cx| {
            InputState::new(window, cx)
                .placeholder("Filter by database, identifier, or description")
        });
        let filter_subscription = cx.subscribe(&cross_filter, |this, _, event, cx| {
            if matches!(event, InputEvent::Change) {
                this.pages[Results::CrossReferences as usize] = 0;
                this.selected_cross_reference = None;
                cx.notify();
            }
        });
        Self {
            record,
            selection: None,
            transcript: None,
            mapped_selection: None,
            haplotypes: None,
            homologs: None,
            gene_tree: None,
            selected_haplotype: None,
            selected_cross_reference: None,
            pages: [0; 4],
            cross_filter,
            _filter_subscription: filter_subscription,
            cancel: None,
            status: None,
        }
    }

    pub fn set_input(
        &mut self,
        record: Option<Arc<ProteinRecord>>,
        selected: Option<ResidueRange>,
        cx: &mut Context<Self>,
    ) {
        let changed = match (&self.record, &record) {
            (Some(current), Some(next)) => !Arc::ptr_eq(current, next),
            (None, None) => false,
            _ => true,
        };
        if changed {
            self.stop();
            self.transcript = None;
            self.mapped_selection = None;
            self.haplotypes = None;
            self.homologs = None;
            self.gene_tree = None;
            self.selected_haplotype = None;
            self.selected_cross_reference = None;
            self.pages = [0; 4];
            self.record = record;
        }
        self.selection = selected;
        cx.notify();
    }

    fn run(&mut self, request: Request, cx: &mut Context<Self>) {
        let Some(record) = self.record.clone() else {
            return;
        };
        self.stop();
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        self.status = Some("Retrieving public data…".into());
        let marker = cancel.clone();
        let task = cx.background_executor().spawn(async move {
            let client = reference_client()?;
            Ok::<_, cargogene_protein_reference::Error>(match request {
                Request::Transcript => Output::Transcript(Arc::new(
                    client.ensembl_transcript_for_record(&record, &cancel)?,
                )),
                Request::Genome(range) => {
                    let (segments, provenance) =
                        client.ensembl_genomic_mapping(&record, range.offsets(), &cancel)?;
                    Output::Genome(range, segments, provenance)
                }
                Request::Lookup(database, id) => {
                    Output::Translation(Box::new(client.lookup(database, &id, &cancel)?))
                }
                Request::CompareTranslation(id) => {
                    let target = client.lookup(Database::Ensembl, &id, &cancel)?;
                    Output::Comparison(record, Box::new(target))
                }
                Request::InterPro(id) => {
                    let features = client.interpro_features(&id, &record.sequence, &cancel)?;
                    Output::InterPro(record, features)
                }
                Request::Haplotypes(context) => {
                    let (entries, source) = client.ensembl_haplotypes(&context, &cancel)?;
                    Output::Haplotypes(entries, source)
                }
                Request::Homologs(context) => {
                    let (entries, source) = client.ensembl_homologs(&context, &cancel)?;
                    Output::Homologs(entries, source)
                }
                Request::GeneTree(context) => {
                    Output::GeneTree(client.ensembl_gene_tree(&context, &cancel)?)
                }
            })
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if marker.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                this.status = None;
                match result {
                    Ok(Output::Transcript(context)) => this.transcript = Some(context),
                    Ok(Output::Genome(range, segments, source)) => {
                        this.mapped_selection = Some((range, segments, source));
                    }
                    Ok(Output::Translation(record)) => {
                        cx.emit(ReferenceEvent::Open(Arc::from(record)))
                    }
                    Ok(Output::Comparison(parent, target)) => {
                        match cargogene_protein_reference::as_protein(&target) {
                            Ok(record) => {
                                cx.emit(ReferenceEvent::Compare(parent, Box::new(record)))
                            }
                            Err(error) => this.status = Some(error.to_string()),
                        }
                    }
                    Ok(Output::InterPro(record, overlay)) => {
                        this.status = Some(format!(
                            "Retrieved {} InterPro features.",
                            overlay.features.len()
                        ));
                        if !overlay.warnings.is_empty() {
                            this.status = Some(overlay.warnings.join(" "));
                        }
                        cx.emit(ReferenceEvent::InterPro(record, Arc::new(overlay)));
                    }
                    Ok(Output::Haplotypes(entries, source)) => {
                        this.haplotypes = Some((entries, source));
                        this.pages[Results::Haplotypes as usize] = 0;
                        this.selected_haplotype = None;
                    }
                    Ok(Output::Homologs(entries, source)) => {
                        this.homologs = Some((entries, source));
                        this.pages[Results::Homologs as usize] = 0;
                    }
                    Ok(Output::GeneTree(tree)) => {
                        let tree = GeneTreeView::new(tree);
                        this.pages[Results::GeneTree as usize] = tree.subject_page();
                        this.gene_tree = Some(tree);
                    }
                    Err(error) => this.status = Some(error.to_string()),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn stop(&mut self) {
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        self.status = None;
    }

    fn actions(&self, record: &ProteinRecord, cx: &Context<Self>) -> Div {
        let cross_reference = record.references.iter().find(|reference| {
            matches!(
                reference.database.to_ascii_lowercase().as_str(),
                "uniprot" | "uniprotkb/swiss-prot" | "uniprotkb/trembl" | "swiss-prot"
            )
        });
        let uniprot = if record.database == Database::UniProt {
            Some(record.accession.clone())
        } else {
            cross_reference.map(|reference| reference.id.clone())
        };
        div()
            .flex()
            .flex_wrap()
            .gap(px(6.))
            .when(record.transcript_id.is_some(), |actions| {
                actions.child(ui::action_button(
                    "load-transcript",
                    "Load transcript and isoforms",
                    cx.listener(move |this, _, _, cx| this.run(Request::Transcript, cx)),
                    cx,
                ))
            })
            .when_some(
                self.selection
                    .filter(|_| record.database == Database::Ensembl),
                |actions, range| {
                    actions.child(ui::action_button(
                        "map-genome",
                        "Map selection to genome",
                        cx.listener(move |this, _, _, cx| this.run(Request::Genome(range), cx)),
                        cx,
                    ))
                },
            )
            .when_some(uniprot, |actions, id| {
                actions.child(ui::action_button(
                    "load-interpro",
                    "Add InterPro features",
                    cx.listener(move |this, _, _, cx| this.run(Request::InterPro(id.clone()), cx)),
                    cx,
                ))
            })
    }

    fn transcript_actions(&self, context: &Arc<TranscriptContext>, cx: &Context<Self>) -> Div {
        let for_haplotypes = context.clone();
        let for_homologs = context.clone();
        let for_tree = context.clone();
        div()
            .flex()
            .flex_wrap()
            .gap(px(6.))
            .when(context.species.is_some(), |actions| {
                actions.child(ui::action_button(
                    "load-haplotypes",
                    "Load protein haplotypes",
                    cx.listener(move |this, _, _, cx| {
                        this.run(Request::Haplotypes(for_haplotypes.clone()), cx)
                    }),
                    cx,
                ))
            })
            .when(
                context.species.is_some() && context.gene_id.is_some(),
                |actions| {
                    actions
                        .child(ui::action_button(
                            "load-homologs",
                            "Load orthologs and paralogs",
                            cx.listener(move |this, _, _, cx| {
                                this.run(Request::Homologs(for_homologs.clone()), cx)
                            }),
                            cx,
                        ))
                        .child(ui::action_button(
                            "load-gene-tree",
                            "Load gene tree",
                            cx.listener(move |this, _, _, cx| {
                                this.run(Request::GeneTree(for_tree.clone()), cx)
                            }),
                            cx,
                        ))
                },
            )
    }

    fn page_range(&self, results: Results, total: usize) -> std::ops::Range<usize> {
        let first = (self.pages[results as usize] * PAGE_SIZE).min(total);
        first..(first + PAGE_SIZE).min(total)
    }

    fn pages(&self, results: Results, total: usize, cx: &Context<Self>) -> Div {
        let range = self.page_range(results, total);
        let count = if range.is_empty() {
            "No matches".to_owned()
        } else {
            format!("{}–{} of {total}", range.start + 1, range.end)
        };
        let key = results as usize;
        div()
            .flex()
            .items_center()
            .gap(px(8.))
            .child(
                div()
                    .flex_1()
                    .text_color(cx.theme().muted_foreground)
                    .child(count),
            )
            .when(range.start > 0, |row| {
                row.child(ui::action_button(
                    ("previous-reference-page", key),
                    "Previous",
                    cx.listener(move |this, _, _, cx| {
                        this.pages[key] = this.pages[key].saturating_sub(1);
                        cx.notify();
                    }),
                    cx,
                ))
            })
            .when(range.end < total, |row| {
                row.child(ui::action_button(
                    ("next-reference-page", key),
                    "Next",
                    cx.listener(move |this, _, _, cx| {
                        this.pages[key] += 1;
                        cx.notify();
                    }),
                    cx,
                ))
            })
    }

    fn haplotypes(
        &self,
        entries: &[ProteinHaplotype],
        source: &Provenance,
        cx: &Context<Self>,
    ) -> Div {
        let results = Results::Haplotypes;
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .child(section_title("Protein haplotypes"))
            .child(self.pages(results, entries.len(), cx))
            .children(self.page_range(results, entries.len()).map(|index| {
                let entry = &entries[index];
                let open = self.selected_haplotype == Some(index);
                let mut summary = vec![
                    entry.name.clone(),
                    format!("{} symbols", entry.sequence.len()),
                ];
                if let Some(count) = entry.count {
                    summary.push(format!("Count {count}"));
                }
                if let Some(frequency) = entry.frequency {
                    summary.push(format!("Frequency {:.3}%", frequency * 100.0));
                }
                div()
                    .flex()
                    .flex_col()
                    .gap(px(4.))
                    .child(result_row(summary.join(" · "), cx).child(ui::action_button(
                        ("haplotype-details", index),
                        if open { "Hide details" } else { "Details" },
                        cx.listener(move |this, _, _, cx| {
                            this.selected_haplotype = (!open).then_some(index);
                            cx.notify();
                        }),
                        cx,
                    )))
                    .when(open, |row| {
                        let sequence = String::from_utf8_lossy(&entry.sequence);
                        let copy = sequence.to_string();
                        let label = entry.name.clone();
                        let symbols = entry.sequence.clone();
                        let source = source.clone();
                        row.child(
                            div()
                                .id(("haplotype-sequence", index))
                                .overflow_x_scroll()
                                .whitespace_nowrap()
                                .font_family(cx.theme().mono_font_family.clone())
                                .child(sequence.to_string()),
                        )
                        .child(ui::action_button(
                            ("copy-haplotype", index),
                            "Copy sequence",
                            cx.listener(move |_, _, _, cx| {
                                cx.write_to_clipboard(ClipboardItem::new_string(copy.clone()));
                            }),
                            cx,
                        ))
                        .child(ui::action_button(
                            ("compare-haplotype", index),
                            "Compare",
                            cx.listener(move |this, _, _, cx| {
                                let Some(parent) = this.record.clone() else {
                                    return;
                                };
                                match cargogene_protein::ProteinSequence::new(symbols.clone()) {
                                    Ok(sequence) => {
                                        let mut variant = cargogene_protein::ProteinRecord::new(
                                            label.clone(),
                                            sequence,
                                        );
                                        variant.source = Some(cargogene_protein::SourceReference {
                                            database: "Ensembl haplotype".into(),
                                            accession: label.clone(),
                                            release: source.release.clone(),
                                            url: Some(source.url.clone()),
                                        });
                                        cx.emit(ReferenceEvent::Compare(parent, Box::new(variant)));
                                    }
                                    Err(error) => {
                                        this.status = Some(error.to_string());
                                        cx.notify();
                                    }
                                }
                            }),
                            cx,
                        ))
                        .when(!entry.variants.is_empty(), |row| {
                            row.child(format!("Variants · {}", entry.variants.join(", ")))
                        })
                        .children(entry.population_frequencies.iter().map(
                            |(population, frequency)| {
                                div().child(format!("{population} · {:.3}%", frequency * 100.0))
                            },
                        ))
                    })
            }))
            .child(source_row("haplotype-source", source, cx))
    }

    fn homologs(&self, entries: &[ProteinHomolog], source: &Provenance, cx: &Context<Self>) -> Div {
        let results = Results::Homologs;
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .child(section_title("Orthologs and paralogs"))
            .child(self.pages(results, entries.len(), cx))
            .children(self.page_range(results, entries.len()).map(|index| {
                let entry = &entries[index];
                let identifier = entry.protein_id.as_ref().unwrap_or(&entry.gene_id);
                let similarity = entry
                    .percent_identity
                    .map_or_else(String::new, |value| format!(" · {:.1}% identity", value));
                result_row(
                    format!(
                        "{} · {} · {identifier}{similarity}",
                        entry.species.replace('_', " "),
                        entry.relationship.replace('_', " ")
                    ),
                    cx,
                )
                .when_some(entry.protein_id.clone(), |row, id| {
                    let compare = id.clone();
                    row.child(ui::action_button(
                        ("open-homolog", index),
                        "Open protein",
                        cx.listener(move |this, _, _, cx| {
                            this.run(Request::Lookup(Database::Ensembl, id.clone()), cx);
                        }),
                        cx,
                    ))
                    .child(ui::action_button(
                        ("compare-homolog", index),
                        "Compare",
                        cx.listener(move |this, _, _, cx| {
                            this.run(Request::CompareTranslation(compare.clone()), cx);
                        }),
                        cx,
                    ))
                })
            }))
            .child(source_row("homolog-source", source, cx))
    }

    fn cross_references(&self, record: &ProteinRecord, cx: &Context<Self>) -> Div {
        let results = Results::CrossReferences;
        let filter = self.cross_filter.read(cx).value().to_lowercase();
        let terms: Vec<_> = filter.split_whitespace().collect();
        let matches: Vec<_> = record
            .references
            .iter()
            .enumerate()
            .filter(|(_, entry)| cross_reference_matches(entry, &terms))
            .collect();
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .child(section_title("Cross-references"))
            .when(record.references.is_empty(), |pane| {
                pane.child("No cross-references supplied.")
            })
            .when(!record.references.is_empty(), |pane| {
                pane.child(Input::new(&self.cross_filter).cleanable(true))
                    .child(self.pages(results, matches.len(), cx))
                    .children(matches[self.page_range(results, matches.len())].iter().map(
                        |&(index, entry)| {
                            let open = self.selected_cross_reference == Some(index);
                            let can_open = entry.database.eq_ignore_ascii_case("UniProt isoform");
                            let id = entry.id.clone();
                            div()
                                .child(
                                    result_row(format!("{} · {}", entry.database, entry.id), cx)
                                        .when(!entry.properties.is_empty(), |row| {
                                            row.child(ui::action_button(
                                                ("cross-reference-details", index),
                                                if open { "Hide details" } else { "Details" },
                                                cx.listener(move |this, _, _, cx| {
                                                    this.selected_cross_reference =
                                                        (!open).then_some(index);
                                                    cx.notify();
                                                }),
                                                cx,
                                            ))
                                        })
                                        .when(can_open, |row| {
                                            row.child(ui::action_button(
                                                ("open-uniprot-isoform", index),
                                                "Open isoform",
                                                cx.listener(move |this, _, _, cx| {
                                                    this.run(
                                                        Request::Lookup(
                                                            Database::UniProt,
                                                            id.clone(),
                                                        ),
                                                        cx,
                                                    );
                                                }),
                                                cx,
                                            ))
                                        }),
                                )
                                .when(open, |row| {
                                    row.children(entry.properties.iter().map(|(key, value)| {
                                        div().child(format!("{key} · {value}"))
                                    }))
                                })
                        },
                    ))
            })
    }

    fn transcript(
        &self,
        context: &TranscriptContext,
        record: &ProteinRecord,
        cx: &Context<Self>,
    ) -> Div {
        let (start, end) = self
            .selection
            .map(|range| (range.start().offset(), range.end()))
            .unwrap_or((0, record.sequence.len()));
        let end = end.min(start.saturating_add(24));
        let rows = (|| {
            let first = context.codon_at(record, start)?;
            let last = context.codon_at(record, end.checked_sub(1)?)?;
            let peptide = record.sequence.get(start..end)?;
            let coding = context.cds.as_deref()?.get(first.cds.start..last.cds.end)?;
            let cdna_range = first
                .cdna
                .zip(last.cdna)
                .map(|(first, last)| first.start..last.end);
            let cdna = cdna_range
                .as_ref()
                .and_then(|range| context.cdna.as_deref()?.get(range.clone()));
            Some((coding, peptide, cdna, cdna_range, first.cds.start))
        })();
        let codons = |symbols: &[u8]| {
            symbols
                .chunks(3)
                .map(|codon| String::from_utf8_lossy(codon))
                .collect::<Vec<_>>()
                .join(" ")
        };
        let sequence_row = |label: &str, content: String| {
            div()
                .flex()
                .gap(px(8.))
                .child(
                    div()
                        .w(px(52.))
                        .text_color(cx.theme().muted_foreground)
                        .child(label.to_owned()),
                )
                .child(
                    div()
                        .whitespace_nowrap()
                        .font_family(cx.theme().mono_font_family.clone())
                        .child(content),
                )
        };
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .pt(px(6.))
            .child(
                div()
                    .font_weight(FontWeight::SEMIBOLD)
                    .child(context.version.map_or_else(
                        || context.id.clone(),
                        |version| format!("{}.{version}", context.id),
                    )),
            )
            .child(
                [context.gene_id.as_deref(), context.assembly.as_deref()]
                    .into_iter()
                    .flatten()
                    .collect::<Vec<_>>()
                    .join(" · "),
            )
            .children(
                context
                    .warnings
                    .iter()
                    .map(|message| div().child(message.clone())),
            )
            .when(rows.is_none(), |pane| {
                pane.child("The transcript has no verified codon mapping for this protein.")
            })
            .when_some(
                rows,
                |pane, (coding, peptide, cdna, cdna_range, cds_start)| {
                    pane.child(div().text_color(cx.theme().muted_foreground).child(format!(
                        "Residues {}–{end} · CDS starts at {}",
                        start + 1,
                        cds_start + 1
                    )))
                    .child(
                        div()
                            .id("transcript-alignment")
                            .overflow_x_scroll()
                            .flex()
                            .flex_col()
                            .when_some(cdna, |pane, cdna| {
                                pane.child(sequence_row("cDNA", codons(cdna)))
                            })
                            .child(sequence_row("CDS", codons(coding)))
                            .child(sequence_row(
                                "Protein",
                                peptide
                                    .iter()
                                    .map(|byte| format!(" {} ", char::from(*byte)))
                                    .collect::<Vec<_>>()
                                    .join(" "),
                            )),
                    )
                    .when_some(cdna_range, |pane, cdna_range| {
                        pane.children(
                            context
                                .exons
                                .iter()
                                .filter(|exon| {
                                    exon.cdna.start < cdna_range.end
                                        && cdna_range.start < exon.cdna.end
                                })
                                .map(|exon| {
                                    div().text_color(cx.theme().muted_foreground).child(format!(
                                        "Exon {} · cDNA {}–{} · {}:{}–{}",
                                        exon.id,
                                        exon.cdna.start + 1,
                                        exon.cdna.end,
                                        exon.genomic.sequence_name,
                                        exon.genomic.range.start + 1,
                                        exon.genomic.range.end,
                                    ))
                                }),
                        )
                    })
                },
            )
            .children(
                context
                    .translations
                    .iter()
                    .enumerate()
                    .map(|(index, translation)| {
                        let id = translation.protein_id.clone();
                        let compare = id.clone();
                        let name = translation
                            .name
                            .as_deref()
                            .unwrap_or(&translation.transcript_id);
                        let length = translation
                            .length
                            .map_or_else(String::new, |length| format!(" · {length} aa"));
                        let canonical = if translation.canonical {
                            " · Canonical"
                        } else {
                            ""
                        };
                        div()
                            .flex()
                            .items_center()
                            .gap(px(8.))
                            .py(px(4.))
                            .border_b_1()
                            .border_color(cx.theme().border)
                            .child(
                                div()
                                    .flex_1()
                                    .min_w_0()
                                    .child(format!("{name} · {id}{length}{canonical}")),
                            )
                            .child(ui::action_button(
                                ("load-isoform", index),
                                "Open isoform",
                                cx.listener(move |this, _, _, cx| {
                                    this.run(Request::Lookup(Database::Ensembl, id.clone()), cx)
                                }),
                                cx,
                            ))
                            .child(ui::action_button(
                                ("compare-isoform", index),
                                "Compare",
                                cx.listener(move |this, _, _, cx| {
                                    this.run(Request::CompareTranslation(compare.clone()), cx);
                                }),
                                cx,
                            ))
                    }),
            )
    }
}

impl Drop for ReferenceView {
    fn drop(&mut self) {
        self.stop();
    }
}

impl Render for ReferenceView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .id("protein-references")
            .overflow_y_scroll()
            .min_h_0()
            .flex_1()
            .min_w_0()
            .flex()
            .flex_col()
            .gap(px(8.))
            .py(px(8.))
            .when_none(&self.record, |pane| {
                pane.child("Look up a matching public protein to see linked references.")
            })
            .when_some(self.record.as_ref(), |pane, record| {
                let version = record
                    .version
                    .as_ref()
                    .map_or_else(String::new, |value| format!(".{value}"));
                pane.child(format!(
                    "{} {}{version}",
                    record.database.name(),
                    record.accession
                ))
                .when_some(record.provenance.release.as_ref(), |pane, release| {
                    pane.child(format!("Release {release}"))
                })
                .child(self.actions(record, cx))
                .when_some(self.status.clone(), |pane, message| {
                    pane.child(
                        ui::status_bar(message, cx).when(self.cancel.is_some(), |bar| {
                            bar.child(ui::action_button(
                                "cancel-reference-job",
                                "Cancel",
                                cx.listener(|this, _, _, cx| {
                                    this.stop();
                                    cx.notify();
                                }),
                                cx,
                            ))
                        }),
                    )
                })
                .children(
                    record
                        .warnings
                        .iter()
                        .map(|warning| div().child(warning.clone())),
                )
                .when_some(self.transcript.as_ref(), |pane, context| {
                    pane.child(self.transcript(context, record, cx))
                        .child(self.transcript_actions(context, cx))
                })
                .when_some(self.haplotypes.as_ref(), |pane, (entries, source)| {
                    pane.child(self.haplotypes(entries, source, cx))
                })
                .when_some(self.homologs.as_ref(), |pane, (entries, source)| {
                    pane.child(self.homologs(entries, source, cx))
                })
                .when_some(self.gene_tree.as_ref(), |pane, tree| {
                    pane.child(tree.render(self, cx))
                })
                .when_some(
                    self.mapped_selection
                        .as_ref()
                        .filter(|(range, _, _)| Some(*range) == self.selection),
                    |pane, (range, segments, source)| {
                        pane.child(format!("Genomic position for residues {range}"))
                            .children(segments.iter().map(|segment| {
                                div().child(format!(
                                    "{} · {}:{}–{} · {} strand",
                                    segment
                                        .assembly
                                        .as_deref()
                                        .unwrap_or("Assembly unavailable"),
                                    segment.sequence_name,
                                    segment.range.start + 1,
                                    segment.range.end,
                                    if segment.strand < 0 {
                                        "Reverse"
                                    } else {
                                        "Forward"
                                    },
                                ))
                            }))
                            .child(source_row("genomic-source", source, cx))
                    },
                )
                .child(self.cross_references(record, cx))
                .child(source_row("record-source", &record.provenance, cx))
            })
    }
}

fn section_title(label: &'static str) -> Div {
    div().font_weight(FontWeight::SEMIBOLD).child(label)
}

fn result_row(label: String, cx: &Context<ReferenceView>) -> Div {
    div()
        .flex()
        .items_center()
        .gap(px(8.))
        .py(px(4.))
        .border_b_1()
        .border_color(cx.theme().border)
        .child(div().min_w_0().flex_1().child(label))
}

fn source_row(id: &'static str, source: &Provenance, cx: &Context<ReferenceView>) -> Div {
    let release = source
        .release
        .as_ref()
        .map_or_else(String::new, |release| format!(" · Release {release}"));
    let details = format!(
        "{}{}\nRetrieved (Unix time) · {}\nSHA-256 · {}",
        source.url, release, source.retrieved_at_unix, source.sha256
    );
    div()
        .flex()
        .items_center()
        .gap(px(8.))
        .child(
            div()
                .flex_1()
                .min_w_0()
                .truncate()
                .text_color(cx.theme().muted_foreground)
                .child(format!("{}{}", source.url, release)),
        )
        .child(ui::action_button(
            id,
            "Copy source",
            cx.listener(move |_, _, _, cx| {
                cx.write_to_clipboard(ClipboardItem::new_string(details.clone()));
            }),
            cx,
        ))
}

fn cross_reference_matches(entry: &CrossReference, terms: &[&str]) -> bool {
    if terms.is_empty() {
        return true;
    }
    let core = format!("{} {}", entry.database, entry.id).to_lowercase();
    let properties: Vec<_> = entry
        .properties
        .iter()
        .map(|(key, value)| format!("{key} {value}").to_lowercase())
        .collect();
    terms.iter().all(|term| {
        core.contains(term) || properties.iter().any(|property| property.contains(term))
    })
}
