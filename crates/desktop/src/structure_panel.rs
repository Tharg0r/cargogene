use crate::{
    protein_lookup::reference_client,
    protein_structure::{StructurePick, StructureView},
    ui,
};
use cargogene_protein::{ProteinSequence, ResidueRange};
use cargogene_protein_reference::{
    AlphaFoldModel, Database, ProteinRecord as ReferenceRecord, Provenance, StructureAsset,
    StructureKind,
};
use cargogene_structure::{ConfidenceSource, Format, Limits, Pae, Structure};
use gpui::{
    component::{
        ActiveTheme,
        input::{Input, InputState},
    },
    prelude::FluentBuilder,
    *,
};
use std::{
    path::PathBuf,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

pub struct StructurePanel {
    sequence: Option<ProteinSequence>,
    selection: Option<ResidueRange>,
    reference: Option<Arc<ReferenceRecord>>,
    structure: Option<Entity<StructureView>>,
    relationship: Option<AlphaFoldModel>,
    models: Vec<AlphaFoldModel>,
    asset_label: Option<String>,
    input: Entity<InputState>,
    status: Option<String>,
    provenance: Option<Provenance>,
    cancel: Option<Arc<AtomicBool>>,
    show_sources: bool,
    _pick: Option<Subscription>,
}

pub struct ResiduePicked(pub ResidueRange);

impl EventEmitter<ResiduePicked> for StructurePanel {}

enum Request {
    Local(PathBuf),
    Pdb(String),
    AlphaFoldList(String),
    AlphaFold(Box<AlphaFoldModel>),
}

enum Output {
    Loaded(Box<Loaded>),
    Models(Vec<AlphaFoldModel>),
}

struct Loaded {
    structure: Arc<Structure>,
    pae: Option<Arc<Pae>>,
    label: String,
    warnings: Vec<String>,
    provenance: Option<Provenance>,
    relationship: Option<AlphaFoldModel>,
}

impl StructurePanel {
    pub fn new(window: &mut Window, cx: &mut Context<Self>) -> Self {
        let input =
            cx.new(|cx| InputState::new(window, cx).placeholder("PDB ID or UniProt accession"));
        Self {
            sequence: None,
            selection: None,
            reference: None,
            structure: None,
            relationship: None,
            models: Vec::new(),
            asset_label: None,
            input,
            status: None,
            provenance: None,
            cancel: None,
            show_sources: true,
            _pick: None,
        }
    }

    pub fn set_input(
        &mut self,
        sequence: ProteinSequence,
        selection: Option<ResidueRange>,
        reference: Option<Arc<ReferenceRecord>>,
        cx: &mut Context<Self>,
    ) {
        let changed = self.sequence.as_ref() != Some(&sequence);
        self.sequence = Some(sequence);
        self.selection = selection;
        self.reference = reference;
        if let Some(view) = &self.structure {
            let binding = changed.then(|| self.reference_sequence());
            view.update(cx, |view, cx| {
                if let Some((sequence, range)) = binding {
                    view.set_reference(sequence, range, cx);
                }
                view.set_selection(selection.map(ResidueRange::offsets), cx);
            });
        }
        cx.notify();
    }

    pub fn load_path(&mut self, path: PathBuf, cx: &mut Context<Self>) {
        self.run(Request::Local(path), cx);
    }

    fn reference_sequence(&self) -> (Arc<[u8]>, Option<std::ops::Range<usize>>) {
        let Some(sequence) = &self.sequence else {
            return (Arc::from([]), None);
        };
        let sequence: Arc<[u8]> = sequence
            .symbols()
            .iter()
            .copied()
            .filter(|&symbol| !matches!(symbol, b'-' | b'.' | b'*'))
            .collect();
        if let Some(model) = &self.relationship {
            if model.matches_sequence(&sequence) {
                (sequence, model.range.clone())
            } else {
                (Arc::from([]), None)
            }
        } else {
            (sequence, None)
        }
    }

    fn choose_local(&mut self, _: &ClickEvent, _: &mut Window, cx: &mut Context<Self>) {
        let picker = cx.prompt_for_paths(PathPromptOptions {
            files: true,
            directories: false,
            multiple: false,
            prompt: Some("Select a PDB or mmCIF file".into()),
        });
        cx.spawn(async move |entity, cx| {
            let result = picker
                .await
                .map_err(|error| error.to_string())
                .and_then(|result| result.map_err(|error| error.to_string()));
            let _ = entity.update(cx, |this, cx| {
                match result {
                    Ok(Some(paths)) => {
                        if let Some(path) = paths.into_iter().next() {
                            this.load_path(path, cx);
                        }
                    }
                    Ok(None) => {}
                    Err(error) => this.status = Some(error),
                }
                cx.notify();
            });
        })
        .detach();
    }

    fn cancel(&mut self) {
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        self.status = None;
    }

    fn run(&mut self, request: Request, cx: &mut Context<Self>) {
        self.cancel();
        let pending = Arc::new(AtomicBool::new(false));
        self.cancel = Some(pending.clone());
        self.status = Some("Opening structure…".into());
        let cancel = pending.clone();
        let task = cx
            .background_executor()
            .spawn(async move { load(request, &cancel) });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if pending.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                this.status = None;
                match result {
                    Ok(Output::Loaded(asset)) => this.install(*asset, cx),
                    Ok(Output::Models(models)) => {
                        if models.is_empty() {
                            this.status = Some("No AlphaFold models found.".into());
                        }
                        this.models = models;
                        this.show_sources = true;
                    }
                    Err(error) => this.status = Some(error),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn install(&mut self, asset: Loaded, cx: &mut Context<Self>) {
        self.relationship = asset.relationship;
        let (reference, range) = self.reference_sequence();
        let mut warnings = asset.warnings;
        if self.relationship.is_some() && self.sequence.is_some() && reference.is_empty() {
            warnings.push("This model does not match the current sequence.".into());
        }
        if !warnings.is_empty() {
            self.status = Some(warnings.join(" "));
        }
        self.asset_label = Some(asset.label);
        self.provenance = asset.provenance;
        self.show_sources = false;
        let entity = cx.new(|cx| {
            let mut view = StructureView::new(asset.structure, reference, range, asset.pae, cx);
            view.set_selection(self.selection.map(ResidueRange::offsets), cx);
            view
        });
        self._pick = Some(cx.subscribe(&entity, |_, _, pick: &StructurePick, cx| {
            if let Some(range) = pick
                .0
                .checked_add(1)
                .and_then(|end| ResidueRange::new(pick.0, end))
            {
                cx.emit(ResiduePicked(range));
            }
        }));
        self.structure = Some(entity);
    }

    fn controls(&self, cx: &Context<Self>) -> Div {
        let pdb = self
            .reference
            .as_ref()
            .map(|record| {
                let mut ids = record
                    .references
                    .iter()
                    .filter(|link| link.database.eq_ignore_ascii_case("PDB"))
                    .map(|link| link.id.as_str())
                    .collect::<Vec<_>>();
                ids.sort_unstable();
                ids.dedup();
                ids.into_iter()
                    .take(12)
                    .map(str::to_owned)
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let accession = self
            .reference
            .as_ref()
            .filter(|reference| reference.database == Database::UniProt)
            .map(|reference| reference.accession.clone());
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap(px(6.))
                    .items_center()
                    .child(ui::action_button(
                        "structure-open-file",
                        "Open local structure…",
                        cx.listener(Self::choose_local),
                        cx,
                    ))
                    .child(
                        div()
                            .flex_1()
                            .min_w(px(180.))
                            .child(Input::new(&self.input)),
                    )
                    .child(ui::action_button(
                        "retrieve-pdb",
                        "Fetch PDB",
                        cx.listener(|this, _, _, cx| {
                            let id = this.input.read(cx).value().trim().to_owned();
                            this.run(Request::Pdb(id), cx);
                        }),
                        cx,
                    ))
                    .child(ui::action_button(
                        "retrieve-alphafold",
                        "Find AlphaFold models",
                        cx.listener(move |this, _, _, cx| {
                            let text = this.input.read(cx).value().trim().to_owned();
                            let id = if text.is_empty() {
                                accession.clone().unwrap_or_default()
                            } else {
                                text
                            };
                            this.run(Request::AlphaFoldList(id), cx);
                        }),
                        cx,
                    )),
            )
            .when(!pdb.is_empty(), |pane| {
                pane.child(
                    div()
                        .flex()
                        .flex_wrap()
                        .gap(px(4.))
                        .children(pdb.into_iter().map(|id| {
                            ui::action_button(
                                SharedString::from(format!("linked-pdb-{id}")),
                                id.clone(),
                                cx.listener(move |this, _, _, cx| {
                                    this.run(Request::Pdb(id.clone()), cx)
                                }),
                                cx,
                            )
                        })),
                )
            })
            .when(!self.models.is_empty(), |pane| {
                pane.child(
                    div().flex().flex_wrap().gap(px(4.)).children(
                        self.models
                            .iter()
                            .cloned()
                            .enumerate()
                            .map(|(index, model)| {
                                let label = model.range.as_ref().map_or_else(
                                    || model.id.clone(),
                                    |range| {
                                        format!("{} · {}–{}", model.id, range.start + 1, range.end)
                                    },
                                );
                                ui::action_button(
                                    ("alphafold-model", index),
                                    label,
                                    cx.listener(move |this, _, _, cx| {
                                        this.run(Request::AlphaFold(Box::new(model.clone())), cx)
                                    }),
                                    cx,
                                )
                            }),
                    ),
                )
            })
    }
}

impl Drop for StructurePanel {
    fn drop(&mut self) {
        self.cancel();
    }
}

impl Render for StructurePanel {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .min_w_0()
            .gap(px(6.))
            .py(px(8.))
            .when_some(self.asset_label.clone(), |pane, name| {
                pane.child(
                    div()
                        .flex()
                        .items_center()
                        .gap(px(8.))
                        .child(div().flex_1().min_w_0().truncate().child(name))
                        .when_some(
                            self.provenance
                                .as_ref()
                                .and_then(|item| item.release.clone()),
                            |pane, version| {
                                pane.child(
                                    div()
                                        .text_color(cx.theme().muted_foreground)
                                        .child(format!("Release {version}")),
                                )
                            },
                        )
                        .child(ui::action_button(
                            "change-structure",
                            if self.show_sources {
                                "Hide sources"
                            } else {
                                "Change structure"
                            },
                            cx.listener(|this, _, _, cx| {
                                this.show_sources = !this.show_sources;
                                cx.notify();
                            }),
                            cx,
                        )),
                )
            })
            .when(self.show_sources, |pane| pane.child(self.controls(cx)))
            .when_some(self.status.clone(), |pane, message| {
                pane.child(
                    ui::status_bar(message, cx).when(self.cancel.is_some(), |bar| {
                        bar.child(ui::action_button(
                            "cancel-structure-load",
                            "Cancel",
                            cx.listener(|this, _, _, cx| {
                                this.cancel();
                                cx.notify();
                            }),
                            cx,
                        ))
                    }),
                )
            })
            .when_some(self.structure.clone(), |pane, view| {
                pane.child(div().flex().flex_1().min_h_0().min_w_0().child(view))
            })
    }
}

fn load(request: Request, cancel: &AtomicBool) -> Result<Output, String> {
    let limits = Limits::default();
    let loaded = match request {
        Request::Local(path) => {
            let format = Format::from_path(&path).ok_or("Select a PDB or mmCIF file.")?;
            let structure = Structure::open(&path, format, ConfidenceSource::None, limits, cancel)
                .map_err(|error| error.to_string())?;
            Loaded {
                structure: Arc::new(structure),
                pae: None,
                label: path
                    .file_name()
                    .unwrap_or(path.as_os_str())
                    .to_string_lossy()
                    .into(),
                warnings: Vec::new(),
                provenance: None,
                relationship: None,
            }
        }
        Request::Pdb(id) => {
            let asset = reference_client()
                .and_then(|client| client.pdb(&id, cancel))
                .map_err(|error| error.to_string())?;
            parse_public(asset, None, cancel)?
        }
        Request::AlphaFoldList(id) => {
            let models = reference_client()
                .and_then(|client| client.alphafold_models(&id, cancel))
                .map_err(|error| error.to_string())?;
            return Ok(Output::Models(models));
        }
        Request::AlphaFold(model) => {
            let asset = reference_client()
                .and_then(|client| client.load_alphafold(&model, cancel))
                .map_err(|error| error.to_string())?;
            parse_public(asset, Some(*model), cancel)?
        }
    };
    Ok(Output::Loaded(Box::new(loaded)))
}

fn parse_public(
    asset: StructureAsset,
    relationship: Option<AlphaFoldModel>,
    cancel: &AtomicBool,
) -> Result<Loaded, String> {
    let confidence = match asset.kind {
        StructureKind::Experimental => ConfidenceSource::None,
        StructureKind::Predicted => ConfidenceSource::AlphaFold,
    };
    let limits = Limits::default();
    let structure = Structure::parse(
        &asset.coordinates,
        Format::Mmcif,
        confidence,
        limits,
        cancel,
    )
    .map_err(|error| error.to_string())?;
    let mut warnings = asset.warnings;
    let pae = asset.pae.and_then(|data| match Pae::parse(&data, limits) {
        Ok(pae) => Some(Arc::new(pae)),
        Err(error) => {
            warnings.push(format!("Predicted aligned error unavailable. {error}"));
            None
        }
    });
    Ok(Loaded {
        structure: Arc::new(structure),
        pae,
        label: asset.id,
        warnings,
        provenance: Some(asset.provenance),
        relationship,
    })
}
