use crate::{
    protein::{ProteinPane, ProteinViewer, ProteinViewerEvent},
    structure_panel::{ResiduePicked, StructurePanel},
    ui,
};
use cargogene_protein::ProteinRecord;
use cargogene_protein_reference::{
    ProteinRecord as ReferenceRecord, annotation_features, interpro_overlay_features,
};
use cargogene_protein_workbench::{save, write_fasta};
use gpui::{component::ActiveTheme, prelude::FluentBuilder, *};
use std::{io, sync::Arc};

mod properties;
mod references;
use properties::PropertiesView;
use references::{ReferenceEvent, ReferenceView};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Pane {
    Sequence,
    Features,
    Properties,
    References,
    Structure,
}

pub struct ProteinDocument {
    viewer: Entity<ProteinViewer>,
    properties: Entity<PropertiesView>,
    reference: Option<Arc<ReferenceRecord>>,
    references: Entity<ReferenceView>,
    structure: Entity<StructurePanel>,
    pane: Pane,
    export_pending: bool,
    status: Option<String>,
    _viewer_subscription: Subscription,
    _reference_subscription: Subscription,
    _structure_subscription: Subscription,
}

pub struct ProteinExtracted(pub ProteinRecord);
pub struct ProteinOpened(pub Arc<ReferenceRecord>);

impl EventEmitter<ProteinExtracted> for ProteinDocument {}
impl EventEmitter<ProteinOpened> for ProteinDocument {}

impl ProteinDocument {
    pub fn new(
        records: Vec<ProteinRecord>,
        reference: Option<Arc<ReferenceRecord>>,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        let viewer = cx.new(|cx| ProteinViewer::new(records, window, cx));
        let properties = cx.new(|_| PropertiesView::new());
        let references = cx.new(|cx| ReferenceView::new(reference.clone(), window, cx));
        let structure = cx.new(|cx| StructurePanel::new(window, cx));
        let structure_subscription =
            cx.subscribe(&structure, |this, _, residue: &ResiduePicked, cx| {
                this.viewer
                    .update(cx, |viewer, cx| viewer.select(Some(residue.0), cx));
            });
        let reference_subscription = cx.subscribe(&references, |this, _, event, cx| match event {
            ReferenceEvent::Open(record) => cx.emit(ProteinOpened(record.clone())),
            ReferenceEvent::InterPro(overlay) => {
                let Some(record) = this.reference.as_ref() else {
                    return;
                };
                let Some(local) = this.viewer.read(cx).active_record() else {
                    return;
                };
                if !record.matches_sequence(local.sequence.symbols()) {
                    this.status = Some("The protein changed before InterPro data arrived.".into());
                } else {
                    let sequence = local.sequence.clone();
                    match interpro_overlay_features(record, overlay) {
                        Ok(features) => {
                            this.viewer.update(cx, |viewer, cx| {
                                viewer.apply_features(&sequence, features, cx)
                            });
                            this.status = None;
                        }
                        Err(error) => this.status = Some(error.to_string()),
                    }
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
            if this.pane == Pane::References {
                this.refresh_references(cx);
            }
            if this.pane == Pane::Structure {
                this.refresh_structure(cx);
            }
            cx.notify();
        });
        Self {
            viewer,
            properties,
            reference,
            references,
            structure,
            pane: Pane::Sequence,
            export_pending: false,
            status: None,
            _viewer_subscription: subscription,
            _reference_subscription: reference_subscription,
            _structure_subscription: structure_subscription,
        }
    }

    fn set_pane(&mut self, pane: Pane, cx: &mut Context<Self>) {
        self.pane = pane;
        match pane {
            Pane::Properties => self.refresh_properties(cx),
            Pane::References => self.refresh_references(cx),
            Pane::Structure => self.refresh_structure(cx),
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
        let reference = self
            .reference
            .as_ref()
            .filter(|reference| reference.matches_sequence(sequence.symbols()))
            .cloned();
        self.structure.update(cx, |panel, cx| {
            panel.set_input(sequence, range, reference, cx)
        });
    }

    pub fn apply_reference(
        &mut self,
        reference: Arc<ReferenceRecord>,
        cx: &mut Context<Self>,
    ) -> Result<(), String> {
        let Some(record) = self.viewer.read(cx).active_record() else {
            return Err("Open a protein before adding reference features.".into());
        };
        if !reference.matches_sequence(record.sequence.symbols()) {
            return Err("The reference sequence differs from the active protein. Open it as a separate document.".into());
        }
        let sequence = record.sequence.clone();
        let features = annotation_features(&reference);
        self.viewer.update(cx, |viewer, cx| {
            viewer.apply_features(&sequence, features, cx)
        });
        self.reference = Some(reference);
        self.set_pane(Pane::References, cx);
        Ok(())
    }

    fn refresh_references(&self, cx: &mut Context<Self>) {
        let viewer = self.viewer.read(cx);
        let selection = viewer.selection();
        let reference = self
            .reference
            .as_ref()
            .filter(|reference| {
                viewer
                    .active_record()
                    .is_some_and(|record| reference.matches_sequence(record.sequence.symbols()))
            })
            .cloned();
        self.references
            .update(cx, |view, cx| view.set_input(reference, selection, cx));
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
    fn export_fasta(&mut self, _: &ClickEvent, _: &mut Window, cx: &mut Context<Self>) {
        if self.export_pending {
            return;
        }
        let viewer = self.viewer.read(cx);
        let Some(record) = viewer.active_record().cloned() else {
            return;
        };
        let selection = viewer.selection();
        let directory = std::env::current_dir().unwrap_or_else(|_| std::env::temp_dir());
        let picker = cx.prompt_for_new_path(
            &directory,
            Some(if selection.is_some() {
                "selection.faa"
            } else {
                "protein.faa"
            }),
        );
        self.export_pending = true;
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
                        let symbols = match selection {
                            Some(selection) => {
                                record.sequence.slice(selection).ok_or_else(|| {
                                    io::Error::new(
                                        io::ErrorKind::InvalidInput,
                                        "Select a valid residue range.",
                                    )
                                })?
                            }
                            None => record.sequence.symbols(),
                        };
                        save(&path, |output| write_fasta(&record, symbols, output))?;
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
        let tabs = [
            (Pane::Sequence, "Sequence"),
            (Pane::Features, "Features"),
            (Pane::Properties, "Properties"),
            (Pane::Structure, "Structure"),
            (Pane::References, "References"),
        ];
        let toolbar = div()
            .flex()
            .items_center()
            .gap(px(4.))
            .pb(px(6.))
            .border_b_1()
            .border_color(cx.theme().border)
            .children(tabs.into_iter().map(|(pane, label)| {
                ui::tab_button(
                    label,
                    label,
                    self.pane == pane,
                    cx.listener(move |this, _, _, cx| this.set_pane(pane, cx)),
                    cx,
                )
            }))
            .child(div().flex_1())
            .when(!self.export_pending, |toolbar| {
                toolbar.child(ui::action_button(
                    "export-protein-fasta",
                    "Export FASTA…",
                    cx.listener(Self::export_fasta),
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
                .when_some(self.status.clone(), |pane, status| {
                    pane.child(ui::status_bar(status, cx))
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
                            Pane::References => self.references.clone().into_any_element(),
                            _ => self.viewer.clone().into_any_element(),
                        }),
                ),
            cx,
        )
    }
}
