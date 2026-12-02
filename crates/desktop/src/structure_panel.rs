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
    record_index: Option<usize>,
    epoch: u64,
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

pub struct ResiduePicked(pub Option<ResidueRange>);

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
            record_index: None,
            epoch: 0,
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
        index: usize,
        sequence: ProteinSequence,
        selection: Option<ResidueRange>,
        reference: Option<Arc<ReferenceRecord>>,
        cx: &mut Context<Self>,
    ) {
        let changed = self.record_index != Some(index)
            || self.sequence.as_ref() != Some(&sequence)
            || reference_identity(self.reference.as_deref())
                != reference_identity(reference.as_deref());
        if changed {
            self.cancel();
            self.structure = None;
            self._pick = None;
            self.relationship = None;
            self.models.clear();
            self.asset_label = None;
            self.provenance = None;
            self.show_sources = true;
        }
        self.record_index = Some(index);
        self.sequence = Some(sequence);
        self.selection = selection;
        self.reference = reference;
        if let Some(view) = &self.structure {
            view.update(cx, |view, cx| {
                view.set_selection(selection.map(ResidueRange::offsets), cx)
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
        self.cancel();
        let epoch = self.epoch;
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
                if this.epoch != epoch {
                    return;
                }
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
        self.epoch = self.epoch.wrapping_add(1);
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        self.status = None;
    }

    fn run(&mut self, request: Request, cx: &mut Context<Self>) {
        self.cancel();
        let epoch = self.epoch;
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
                if this.epoch != epoch || pending.load(Ordering::Relaxed) {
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
            warnings.push("The model cannot be linked to the active protein sequence.".into());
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
        self._pick = Some(
            cx.subscribe(&entity, |this, sender, pick: &StructurePick, cx| {
                if this
                    .structure
                    .as_ref()
                    .is_some_and(|active| active == &sender)
                {
                    let selection = pick.0.and_then(|offset| {
                        offset
                            .checked_add(1)
                            .and_then(|end| ResidueRange::new(offset, end))
                    });
                    cx.emit(ResiduePicked(selection));
                }
            }),
        );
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

fn reference_identity(
    reference: Option<&ReferenceRecord>,
) -> Option<(Database, &str, Option<&str>, &str)> {
    reference.map(|record| {
        (
            record.database,
            record.accession.as_str(),
            record.version.as_deref(),
            record.provenance.sha256.as_str(),
        )
    })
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
    mut relationship: Option<AlphaFoldModel>,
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
    if confidence == ConfidenceSource::AlphaFold
        && !structure
            .entry_id()
            .is_some_and(|id| id.eq_ignore_ascii_case(&asset.id))
    {
        return Err("The AlphaFold coordinate entry ID does not match the selected model.".into());
    }
    let peptides = structure
        .model_numbers()
        .next()
        .and_then(|model| structure.deposited_peptides(model));
    if let Some(model) = &mut relationship
        && let Some(sequence) = model.sequence.as_ref()
        && !matches!(peptides.as_deref(), Some([peptide]) if peptide.eq_ignore_ascii_case(sequence))
    {
        model.sequence = None;
        model.range = None;
        warnings
            .push("The deposited peptide does not match the AlphaFold sequence metadata.".into());
    }
    let pae = asset.pae.and_then(|data| {
        let residues = peptides
            .as_ref()
            .map(|chains| chains.iter().map(Vec::len).sum());
        match Pae::parse(&data, limits) {
            Ok(pae) if residues == Some(pae.size()) => Some(Arc::new(pae)),
            Ok(_) => {
                warnings.push(
                    "The PAE matrix size does not match the deposited model residues.".into(),
                );
                None
            }
            Err(error) => {
                warnings.push(format!("Predicted aligned error unavailable. {error}"));
                None
            }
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

#[cfg(test)]
mod tests {
    use super::{Loaded, parse_public};
    use cargogene_protein_reference::{AlphaFoldModel, Provenance, StructureAsset, StructureKind};
    use std::sync::atomic::AtomicBool;

    const FRAGMENT: &str = "data_AF-P00001-F2
_entry.id AF-P00001-F2
loop_
_entity.id
_entity.type
1 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 'polypeptide(L)' GAS
loop_
_atom_site.label_asym_id
_atom_site.label_comp_id
_atom_site.label_atom_id
_atom_site.type_symbol
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
A GLY CA C 1 1 0.0 0.0 0.0
A SER CA C 1 3 4.0 0.0 0.0
";

    fn fragment(pae: &[u8], sequence: &[u8]) -> Loaded {
        let provenance = Provenance {
            url: "https://alphafold.ebi.ac.uk/files/AF-P00001-F2-model_v6.cif".into(),
            release: Some("6".into()),
            retrieved_at_unix: 0,
            sha256: "test".into(),
        };
        let model = AlphaFoldModel {
            id: "AF-P00001-F2".into(),
            version: Some("6".into()),
            sequence: Some(sequence.to_vec()),
            range: Some(4..7),
            coordinates_url: provenance.url.clone(),
            pae_url: None,
        };
        let asset = StructureAsset {
            id: model.id.clone(),
            kind: StructureKind::Predicted,
            coordinates: FRAGMENT.as_bytes().to_vec(),
            pae: Some(pae.to_vec()),
            sequence: model.sequence.clone(),
            range: model.range.clone(),
            provenance,
            pae_provenance: None,
            warnings: Vec::new(),
        };
        parse_public(asset, Some(model), &AtomicBool::new(false)).unwrap()
    }

    #[test]
    fn pae_axis_uses_the_deposited_fragment_including_missing_atoms() {
        let loaded = fragment(
            br#"{"predicted_aligned_error":[[0,2,3],[2,0,2],[3,2,0]]}"#,
            b"GAS",
        );
        assert_eq!(loaded.pae.unwrap().size(), 3);
        assert_eq!(loaded.relationship.unwrap().range, Some(4..7));
        assert!(loaded.warnings.is_empty());

        let loaded = fragment(br#"{"predicted_aligned_error":[[0,2],[2,0]]}"#, b"GAT");
        assert!(loaded.pae.is_none());
        assert!(loaded.relationship.unwrap().range.is_none());
        assert_eq!(loaded.warnings.len(), 2);
    }
}
