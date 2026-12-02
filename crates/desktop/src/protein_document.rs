use crate::{
    coding_sequences::coding_coordinates,
    protein::{ProteinPane, ProteinViewer, ProteinViewerEvent},
    structure_panel::{ResiduePicked, StructurePanel},
    ui,
};
use cargogene_protein::{ProteinRecord, ResidueRange};
use cargogene_protein_reference::{
    ProteinRecord as ReferenceRecord, annotation_features, interpro_overlay_features,
};
use cargogene_protein_workbench::{
    Translation, fasta_losses, read_predictions, save, write_fasta, write_feature_csv,
    write_feature_pdf, write_feature_svg, write_working_protein,
};
use gpui::{component::ActiveTheme, prelude::FluentBuilder, *};
use std::{
    collections::HashMap,
    io::{self, BufReader},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

mod compare;
mod homology;
mod properties;
mod references;
use compare::{ApplyTransfer, ComparePick, CompareView};
use homology::{HomologyPick, HomologyView};
use properties::PropertiesView;
use references::{ReferenceEvent, ReferenceView};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Pane {
    Sequence,
    Features,
    Properties,
    References,
    Structure,
    Compare,
    Coding,
}

#[derive(Default)]
pub enum ProteinOrigin {
    #[default]
    File,
    Reference(Arc<ReferenceRecord>),
    Coding(Arc<Translation>),
}

pub struct ProteinDocument {
    viewer: Entity<ProteinViewer>,
    properties: Entity<PropertiesView>,
    reference_by_record: HashMap<usize, Arc<ReferenceRecord>>,
    references: Entity<ReferenceView>,
    structure: Entity<StructurePanel>,
    comparison: Entity<CompareView>,
    homology: Entity<HomologyView>,
    coding: Option<Arc<Translation>>,
    pane: Pane,
    export_pending: bool,
    show_exports: bool,
    show_homology: bool,
    prediction_job: Option<Arc<AtomicBool>>,
    status: Option<String>,
    _viewer_subscription: Subscription,
    _reference_subscription: Subscription,
    _structure_subscription: Subscription,
    _comparison_subscriptions: [Subscription; 2],
    _homology_subscription: Subscription,
}

#[derive(Clone, Copy)]
enum Export {
    Working,
    Fasta,
    Csv,
    Svg,
    Pdf,
}

impl Export {
    fn label(self) -> &'static str {
        match self {
            Self::Working => "Save working protein…",
            Self::Fasta => "Sequence FASTA…",
            Self::Csv => "Features CSV…",
            Self::Svg => "Feature map SVG…",
            Self::Pdf => "Feature map PDF…",
        }
    }

    fn filename(self, selection: Option<ResidueRange>) -> &'static str {
        match self {
            Self::Working => "protein.cgprotein",
            Self::Fasta if selection.is_some() => "selection.faa",
            Self::Fasta => "protein.faa",
            Self::Csv => "protein-features.csv",
            Self::Svg => "protein-feature-map.svg",
            Self::Pdf => "protein-feature-map.pdf",
        }
    }
}

pub struct ProteinExtracted(pub Box<ProteinRecord>);
pub struct ProteinOpened(pub Arc<ReferenceRecord>);

impl EventEmitter<ProteinExtracted> for ProteinDocument {}
impl EventEmitter<ProteinOpened> for ProteinDocument {}

impl Drop for ProteinDocument {
    fn drop(&mut self) {
        if let Some(cancel) = &self.prediction_job {
            cancel.store(true, Ordering::Relaxed);
        }
    }
}

impl ProteinDocument {
    pub fn new(
        records: Vec<ProteinRecord>,
        origin: ProteinOrigin,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        let (reference, coding) = match origin {
            ProteinOrigin::File => (None, None),
            ProteinOrigin::Reference(record) => (Some(record), None),
            ProteinOrigin::Coding(translation) => (None, Some(translation)),
        };
        let viewer = cx.new(|cx| ProteinViewer::new(records, window, cx));
        let properties = cx.new(|_| PropertiesView::new());
        let references = cx.new(|cx| ReferenceView::new(reference.clone(), window, cx));
        let structure = cx.new(|cx| StructurePanel::new(window, cx));
        let comparison = cx.new(|cx| CompareView::new(window, cx));
        let homology = cx.new(HomologyView::new);
        let homology_subscription = cx.subscribe(&homology, |this, _, pick: &HomologyPick, cx| {
            this.viewer
                .update(cx, |viewer, cx| viewer.select(Some(pick.0), cx));
            this.set_pane(Pane::Sequence, cx);
        });
        let comparison_subscriptions = [
            cx.subscribe(&comparison, |this, _, pick: &ComparePick, cx| {
                this.viewer.update(cx, |viewer, cx| {
                    viewer.select(Some(pick.0), cx);
                });
                this.set_pane(Pane::Sequence, cx);
            }),
            cx.subscribe(&comparison, |this, _, event: &ApplyTransfer, cx| {
                if this.viewer.update(cx, |viewer, cx| {
                    viewer.apply_features(&event.0, event.1.clone(), cx)
                }) {
                    this.set_pane(Pane::Features, cx);
                } else {
                    this.status =
                        Some("The target sequence changed. Run the alignment again.".into());
                    cx.notify();
                }
            }),
        ];
        let structure_subscription =
            cx.subscribe(&structure, |this, _, residue: &ResiduePicked, cx| {
                this.viewer
                    .update(cx, |viewer, cx| viewer.select(residue.0, cx));
            });
        let reference_subscription = cx.subscribe(&references, |this, _, event, cx| match event {
            ReferenceEvent::Open(record) => cx.emit(ProteinOpened(record.clone())),
            ReferenceEvent::Compare(anchor, target) => {
                if this
                    .current_reference(cx)
                    .is_some_and(|record| Arc::ptr_eq(&record, anchor))
                {
                    this.show_homology = false;
                    this.set_pane(Pane::Compare, cx);
                    this.comparison.update(cx, |view, cx| {
                        view.select_related(target.as_ref().clone(), cx)
                    });
                }
            }
            ReferenceEvent::InterPro(requested, overlay) => {
                let Some(local) = this.viewer.read(cx).active_record() else {
                    return;
                };
                if let Some(record) = this
                    .current_reference(cx)
                    .filter(|record| Arc::ptr_eq(record, requested))
                {
                    let sequence = local.sequence.clone();
                    match interpro_overlay_features(&record, overlay) {
                        Ok(features) => {
                            this.viewer.update(cx, |viewer, cx| {
                                viewer.apply_features(&sequence, features, cx)
                            });
                            this.status = None;
                        }
                        Err(error) => this.status = Some(error.to_string()),
                    }
                } else {
                    this.status = Some("The protein changed before InterPro data arrived.".into());
                }
                cx.notify();
            }
        });
        let subscription = cx.subscribe(&viewer, |this, _, event: &ProteinViewerEvent, cx| {
            if let ProteinViewerEvent::Extracted(record) = event {
                cx.emit(ProteinExtracted(record.clone()));
            }
            if this.pane == Pane::Properties {
                this.refresh_properties(cx);
            }
            this.refresh_references(cx);
            if this.pane == Pane::Structure || matches!(event, ProteinViewerEvent::RecordChanged) {
                this.refresh_structure(cx);
            }
            if this.pane == Pane::Compare && matches!(event, ProteinViewerEvent::RecordChanged) {
                this.refresh_comparison(cx);
            }
            cx.notify();
        });
        Self {
            viewer,
            properties,
            reference_by_record: reference.into_iter().map(|record| (0, record)).collect(),
            references,
            structure,
            comparison,
            homology,
            coding,
            pane: Pane::Sequence,
            export_pending: false,
            show_exports: false,
            show_homology: false,
            prediction_job: None,
            status: None,
            _viewer_subscription: subscription,
            _reference_subscription: reference_subscription,
            _structure_subscription: structure_subscription,
            _comparison_subscriptions: comparison_subscriptions,
            _homology_subscription: homology_subscription,
        }
    }

    fn set_pane(&mut self, pane: Pane, cx: &mut Context<Self>) {
        self.pane = pane;
        match pane {
            Pane::Properties => self.refresh_properties(cx),
            Pane::References => self.refresh_references(cx),
            Pane::Structure => self.refresh_structure(cx),
            Pane::Compare => self.refresh_comparison(cx),
            Pane::Coding => {}
            Pane::Sequence | Pane::Features => {
                let target = if pane == Pane::Sequence {
                    ProteinPane::Sequence
                } else {
                    ProteinPane::Features
                };
                self.viewer
                    .update(cx, |viewer, cx| viewer.set_pane(target, cx));
            }
        }
        cx.notify();
    }

    fn refresh_structure(&self, cx: &mut Context<Self>) {
        let viewer = self.viewer.read(cx);
        let Some(record) = viewer.active_record() else {
            return;
        };
        let sequence = record.sequence.clone();
        let range = viewer.selection();
        let index = viewer.active_index();
        let reference = self.current_reference(cx);
        self.structure.update(cx, |panel, cx| {
            panel.set_input(index, sequence, range, reference, cx)
        });
    }

    pub fn apply_reference(
        &mut self,
        reference: Arc<ReferenceRecord>,
        cx: &mut Context<Self>,
    ) -> Result<(), String> {
        let viewer = self.viewer.read(cx);
        let Some(record) = viewer.active_record() else {
            return Err("Open a protein before adding reference features.".into());
        };
        if !reference.matches_sequence(record.sequence.symbols()) {
            return Err("The reference sequence differs from the active protein. Open it as a separate document.".into());
        }
        let sequence = record.sequence.clone();
        let record_index = viewer.active_index();
        let features = annotation_features(&reference);
        self.viewer.update(cx, |viewer, cx| {
            viewer.apply_features(&sequence, features, cx)
        });
        self.reference_by_record.insert(record_index, reference);
        self.set_pane(Pane::References, cx);
        Ok(())
    }

    fn current_reference(&self, cx: &App) -> Option<Arc<ReferenceRecord>> {
        let viewer = self.viewer.read(cx);
        let sequence = &viewer.active_record()?.sequence;
        self.reference_by_record
            .get(&viewer.active_index())
            .filter(|reference| reference.matches_sequence(sequence.symbols()))
            .cloned()
    }

    fn refresh_references(&self, cx: &mut Context<Self>) {
        let selection = self.viewer.read(cx).selection();
        let reference = self.current_reference(cx);
        self.references
            .update(cx, |view, cx| view.set_input(reference, selection, cx));
    }

    fn refresh_comparison(&self, cx: &mut Context<Self>) {
        let viewer = self.viewer.read(cx);
        if let Some(active) = viewer.active_record() {
            let candidates = viewer
                .records()
                .iter()
                .filter(|record| !std::ptr::eq(*record, active))
                .cloned()
                .collect();
            let index = viewer.active_index();
            let active = active.clone();
            let query = active.clone();
            self.comparison
                .update(cx, |view, cx| view.set_input(index, active, candidates, cx));
            self.homology
                .update(cx, |view, cx| view.set_query(index, Some(query), cx));
        }
    }

    fn refresh_properties(&self, cx: &mut Context<Self>) {
        let viewer = self.viewer.read(cx);
        if let Some(record) = viewer.active_record() {
            let sequence = record.sequence.clone();
            let range = viewer.selection();
            self.properties
                .update(cx, |view, cx| view.set_input(sequence, range, cx));
        }
    }

    fn open_predictions(&mut self, _: &ClickEvent, _: &mut Window, cx: &mut Context<Self>) {
        if self.prediction_job.is_some() {
            return;
        }
        let viewer = self.viewer.read(cx);
        let Some(record) = viewer.active_record() else {
            return;
        };
        let binding = viewer.active_index();
        let sequence = record.sequence.clone();
        let cancel = Arc::new(AtomicBool::new(false));
        self.prediction_job = Some(cancel.clone());
        let worker_cancel = cancel.clone();
        let picker = cx.prompt_for_paths(PathPromptOptions {
            files: true,
            directories: false,
            multiple: false,
            prompt: Some("Select a prediction track TSV".into()),
        });
        cx.spawn(async move |entity, cx| {
            let result = async {
                let paths = picker
                    .await
                    .map_err(|error| error.to_string())?
                    .map_err(|error| error.to_string())?;
                let Some(path) = paths.and_then(|paths| paths.into_iter().next()) else {
                    return Ok(None);
                };
                let snapshot = sequence.clone();
                cx.background_executor()
                    .spawn(async move {
                        let name = path
                            .file_name()
                            .unwrap_or(path.as_os_str())
                            .to_string_lossy();
                        let file = std::fs::File::open(&path)?;
                        read_predictions(BufReader::new(file), &snapshot, &name, &worker_cancel)
                            .map(Some)
                    })
                    .await
                    .map_err(|error| error.to_string())
            }
            .await;
            let _ = entity.update(cx, |this, cx| {
                if cancel.load(Ordering::Relaxed) {
                    return;
                }
                this.prediction_job = None;
                match result {
                    Ok(Some(features)) => {
                        let count = features.len();
                        let applied = this.viewer.update(cx, |viewer, cx| {
                            viewer.active_index() == binding
                                && viewer.apply_features(&sequence, features, cx)
                        });
                        if applied {
                            this.set_pane(Pane::Features, cx);
                            this.status = Some(format!("Read {count} predictions."));
                        } else {
                            this.status =
                                Some("The active protein changed before the file was read.".into());
                        }
                    }
                    Ok(None) => {}
                    Err(error) => this.status = Some(error),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn export(&mut self, format: Export, cx: &mut Context<Self>) {
        if self.export_pending {
            return;
        }
        let viewer = self.viewer.read(cx);
        let Some(record) = viewer.active_record().cloned() else {
            return;
        };
        let selection = viewer.selection();
        let directory = std::env::current_dir().unwrap_or_else(|_| std::env::temp_dir());
        let picker = cx.prompt_for_new_path(&directory, Some(format.filename(selection)));
        self.export_pending = true;
        self.show_exports = false;
        self.status = None;
        cx.spawn(async move |entity, cx| {
            let result = async {
                let path = picker
                    .await
                    .map_err(|error| error.to_string())?
                    .map_err(|error| error.to_string())?;
                let Some(path) = path else {
                    return Ok(None);
                };
                cx.background_executor()
                    .spawn(async move {
                        save(&path, |output| match format {
                            Export::Working => write_working_protein(&record, output),
                            Export::Fasta => {
                                if let Some(range) = selection {
                                    let fragment = record.extract(range).ok_or_else(|| {
                                        io::Error::new(
                                            io::ErrorKind::InvalidInput,
                                            "Select a valid residue range.",
                                        )
                                    })?;
                                    write_fasta(&fragment, output)
                                } else {
                                    write_fasta(&record, output)
                                }
                            }
                            Export::Csv => write_feature_csv(&record, output),
                            Export::Svg => write_feature_svg(&record, output),
                            Export::Pdf => write_feature_pdf(&record, output),
                        })?;
                        Ok::<_, io::Error>(Some(format!("Saved {}", path.display())))
                    })
                    .await
                    .map_err(|error| error.to_string())
            }
            .await;
            let _ = entity.update(cx, |this, cx| {
                this.export_pending = false;
                this.status = match result {
                    Ok(status) => status,
                    Err(error) => Some(error),
                };
                cx.notify();
            });
        })
        .detach();
    }
}

impl Render for ProteinDocument {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let (title, metadata) = self.viewer.read(cx).active_record().map_or_else(
            || ("Protein".to_owned(), String::new()),
            |record| {
                let length = record.sequence.len();
                let metadata = record.accession.as_ref().map_or_else(
                    || format!("{length} aa"),
                    |accession| format!("{length} aa · {accession}"),
                );
                (record.name.clone(), metadata)
            },
        );
        let fasta_is_lossy = self
            .viewer
            .read(cx)
            .active_record()
            .is_some_and(|record| fasta_losses(record).next().is_some());
        let tabs = [
            (Pane::Sequence, "Sequence"),
            (Pane::Features, "Features"),
            (Pane::Properties, "Properties"),
            (Pane::Structure, "Structure"),
            (Pane::Compare, "Compare"),
            (Pane::References, "References"),
        ];
        let toolbar = div()
            .flex()
            .flex_wrap()
            .items_center()
            .gap(px(4.))
            .pb(px(6.))
            .border_b_1()
            .border_color(cx.theme().border)
            .children(
                tabs.into_iter()
                    .chain(self.coding.as_ref().map(|_| (Pane::Coding, "CDS")))
                    .map(|(pane, label)| {
                        ui::tab_button(
                            label,
                            label,
                            self.pane == pane,
                            cx.listener(move |this, _, _, cx| this.set_pane(pane, cx)),
                            cx,
                        )
                    }),
            )
            .child(div().flex_1())
            .when(
                self.pane == Pane::Features && self.prediction_job.is_none(),
                |toolbar| {
                    toolbar.child(ui::action_button(
                        "open-prediction-track",
                        "Add prediction track…",
                        cx.listener(Self::open_predictions),
                        cx,
                    ))
                },
            )
            .when(!self.export_pending, |toolbar| {
                toolbar.child(ui::action_button(
                    "export-protein",
                    "Export…",
                    cx.listener(|this, _, _, cx| {
                        this.show_exports = !this.show_exports;
                        cx.notify();
                    }),
                    cx,
                ))
            });
        ui::document_pane(
            title,
            metadata,
            div()
                .flex()
                .flex_col()
                .flex_1()
                .min_h_0()
                .min_w_0()
                .child(toolbar)
                .when(self.show_exports, |pane| pane.child(div().flex().flex_col().gap(px(4.)).py(px(6.))
                    .child(div().flex().flex_wrap().gap(px(6.)).children(
                        [Export::Working, Export::Fasta, Export::Csv, Export::Svg, Export::Pdf].into_iter().map(|format| {
                            ui::action_button(format.label(), format.label(), cx.listener(
                                move |this, _, _, cx| this.export(format, cx)
                            ), cx)
                        }),
                    ))
                    .when(fasta_is_lossy, |pane| pane.child(
                        div().text_color(cx.theme().muted_foreground).child(
                            "FASTA saves the sequence and header. Save a working protein to reopen its annotations and sources together.",
                        )
                    ))
                ))
                .when_some(self.status.clone(), |pane, status| {
                    pane.child(ui::status_bar(status, cx))
                })
                .when(self.prediction_job.is_some(), |pane| {
                    pane.child(ui::status_bar("Opening predictions…", cx).child(ui::action_button(
                        "cancel-prediction-track", "Cancel", cx.listener(|this, _, _, cx| {
                            if let Some(cancel) = this.prediction_job.take() {
                                cancel.store(true, Ordering::Relaxed);
                            }
                            cx.notify();
                        }), cx,
                    )))
                })
                .child(
                    div()
                        .flex()
                        .flex_1()
                        .min_h_0()
                        .min_w_0()
                        .child(match self.pane {
                            Pane::Properties => self.properties.clone().into_any_element(),
                            Pane::Structure => self.structure.clone().into_any_element(),
                            Pane::Compare => div().flex().flex_col().flex_1().min_h_0().min_w_0()
                                .child(div().flex().gap(px(6.)).pt(px(6.)).children([
                                    (false, "Alignments and dot plots"),
                                    (true, "Homology results"),
                                ].into_iter().map(|(show, label)| ui::tab_button(
                                    label, label, self.show_homology == show, cx.listener(move |this, _, _, cx| {
                                        this.show_homology = show;
                                        cx.notify();
                                    }), cx,
                                ))))
                                .child(if self.show_homology {
                                    self.homology.clone().into_any_element()
                                } else {
                                    self.comparison.clone().into_any_element()
                                }).into_any_element(),
                            Pane::Coding => {
                                let viewer = self.viewer.read(cx);
                                let selection = viewer.selection();
                                let translation = self.coding.as_ref().filter(|translation| {
                                    viewer.active_record().is_some_and(|record| {
                                        translation.record.sequence.symbols().eq_ignore_ascii_case(record.sequence.symbols())
                                    })
                                });
                                match translation {
                                    Some(translation) => div().id("linked-coding-sequence")
                                        .flex_1().min_h_0().min_w_0().overflow_y_scroll()
                                        .child(coding_coordinates(translation, selection, cx)).into_any_element(),
                                    None => div().child("The current sequence differs from the CDS translation.").into_any_element(),
                                }
                            }
                            Pane::References => self.references.clone().into_any_element(),
                            _ => self.viewer.clone().into_any_element(),
                        }),
                ),
            cx,
        )
    }
}
