use crate::{
    coding_sequences::{CodingSequences, OpenTranslatedProtein},
    protein_document::{ProteinDocument, ProteinExtracted, ProteinOpened, ProteinOrigin},
    protein_lookup::{LookupEvent, ProteinLookup},
    structure_panel::StructurePanel,
    ui,
};
use cargogene_import::{Document, Format, Limits, import, import_cram};
use cargogene_protein::ProteinRecord;
use cargogene_protein_reference::{ProteinRecord as ReferenceRecord, as_protein};
use cargogene_protein_workbench::{LoadMode, read_proteins, read_working_protein};
use gpui::prelude::FluentBuilder;
use gpui::*;
use std::{
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

actions!(
    cargogene,
    [Open, OpenCramWithReference, LookupProtein, LookupStructure]
);

pub struct Workbench {
    focus: FocusHandle,
    documents: Vec<OpenDocument>,
    selected: Option<usize>,
    picking: bool,
    cancel: Option<Arc<AtomicBool>>,
    status: Option<String>,
    lookup: Option<Entity<ProteinLookup>>,
}

struct OpenDocument {
    title: String,
    source: Option<Arc<Document>>,
    path: Option<PathBuf>,
    view: DocumentView,
}

enum Opened {
    Imported(Box<Document>, std::io::Result<Vec<ProteinRecord>>),
    Working(Box<ProteinRecord>),
}

enum DocumentView {
    File,
    PendingProtein(Vec<ProteinRecord>, ProteinOrigin),
    Protein(Entity<ProteinDocument>),
    PendingStructure(Option<PathBuf>),
    Structure(Entity<StructurePanel>),
    Coding(Entity<CodingSequences>),
}

fn filename(path: &Path) -> String {
    path.file_name()
        .unwrap_or(path.as_os_str())
        .to_string_lossy()
        .into_owned()
}

impl Workbench {
    pub fn new(window: &mut Window, cx: &mut Context<Self>) -> Self {
        let focus = cx.focus_handle();
        window.focus(&focus, cx);
        Self {
            focus,
            documents: vec![],
            selected: None,
            picking: false,
            cancel: None,
            status: None,
            lookup: None,
        }
    }

    fn open(&mut self, _: &Open, _: &mut Window, cx: &mut Context<Self>) {
        self.lookup = None;
        self.pick_file(false, cx);
    }

    fn lookup_protein(&mut self, _: &LookupProtein, window: &mut Window, cx: &mut Context<Self>) {
        self.show_lookup(window, cx);
    }

    fn lookup_structure(&mut self, _: &LookupStructure, _: &mut Window, cx: &mut Context<Self>) {
        self.open_structure(None, cx);
    }

    fn open_structure(&mut self, path: Option<PathBuf>, cx: &mut Context<Self>) {
        let title = path.as_deref().map_or_else(|| "Structure".into(), filename);
        self.lookup = None;
        self.selected = Some(self.documents.len());
        self.documents.push(OpenDocument {
            title,
            source: None,
            path: path.clone(),
            view: DocumentView::PendingStructure(path),
        });
        cx.notify();
    }

    fn show_lookup(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if self.lookup.is_some() {
            return;
        }
        let target = self
            .selected
            .and_then(|index| match &self.documents[index].view {
                DocumentView::Protein(protein) => Some(protein.clone()),
                _ => None,
            });
        let entity = cx.new(|cx| ProteinLookup::new(target.is_some(), window, cx));
        cx.subscribe(&entity, move |this, _, event: &LookupEvent, cx| {
            this.status = None;
            match event {
                LookupEvent::Open(record) => this.open_reference(record.clone(), cx),
                LookupEvent::Overlay(record) => {
                    if let Some(target) = &target {
                        match target.update(cx, |document, cx| {
                            document.apply_reference(record.clone(), cx)
                        }) {
                            Ok(()) => this.lookup = None,
                            Err(error) => this.status = Some(error),
                        }
                    }
                }
                LookupEvent::Close => this.lookup = None,
            }
            cx.notify();
        })
        .detach();
        self.lookup = Some(entity);
        cx.notify();
    }

    fn open_cram_with_reference(
        &mut self,
        _: &OpenCramWithReference,
        _: &mut Window,
        cx: &mut Context<Self>,
    ) {
        self.pick_file(true, cx);
    }

    fn pick_file(&mut self, with_reference: bool, cx: &mut Context<Self>) {
        if self.picking || self.cancel.is_some() {
            return;
        }
        self.picking = true;
        let prompt = with_reference.then(|| "Select a CRAM file".into());
        let picker = cx.prompt_for_paths(file_prompt(prompt));
        cx.spawn(async move |view, cx| {
            let result = async {
                let paths = picker
                    .await
                    .map_err(|e| e.to_string())?
                    .map_err(|e| e.to_string())?;
                let Some(path) = paths.and_then(|paths| paths.into_iter().next()) else {
                    return Ok(None);
                };
                let reference = if with_reference {
                    let picker = cx.update(|cx| {
                        cx.prompt_for_paths(file_prompt(Some(
                            "Select a FASTA reference with a .fai index".into(),
                        )))
                    });
                    let paths = picker
                        .await
                        .map_err(|e| e.to_string())?
                        .map_err(|e| e.to_string())?;
                    let Some(reference) = paths.and_then(|paths| paths.into_iter().next()) else {
                        return Ok(None);
                    };
                    Some(reference)
                } else {
                    None
                };
                Ok(Some((path, reference)))
            }
            .await;
            let _ = view.update(cx, |this, cx| {
                this.picking = false;
                match result {
                    Ok(Some((path, reference))) => this.load(path, reference, cx),
                    Err(message) => this.status = Some(message),
                    Ok(None) => (),
                }
                cx.notify();
            });
        })
        .detach();
    }

    fn load(&mut self, path: PathBuf, reference: Option<PathBuf>, cx: &mut Context<Self>) {
        if reference.is_none() && cargogene_structure::Format::from_path(&path).is_some() {
            self.open_structure(Some(path), cx);
            return;
        }
        let name = filename(&path);
        let opened_path = path.clone();
        self.status = Some(format!("Opening {name}…"));
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        let job = cx.background_executor().spawn(async move {
            if reference.is_none()
                && path
                    .extension()
                    .is_some_and(|ext| ext.eq_ignore_ascii_case("cgprotein"))
            {
                return read_working_protein(&path, &cancel)
                    .map(|record| Opened::Working(Box::new(record)));
            }
            let limits = Limits::default();
            let source = match reference {
                Some(reference) => import_cram(&path, &reference, limits, &cancel),
                None => import(&path, limits, &cancel),
            }?;
            let proteins = read_proteins(&source, LoadMode::Declared, &cancel);
            Ok(Opened::Imported(Box::new(source), proteins))
        });
        cx.spawn(async move |view, cx| {
            let result = job.await;
            let _ = view.update(cx, |this, cx| {
                let canceled = this
                    .cancel
                    .take()
                    .is_some_and(|flag| flag.load(Ordering::Relaxed));
                this.status = None;
                if !canceled {
                    match result {
                        Ok(Opened::Working(record)) => {
                            this.selected = Some(this.documents.len());
                            this.documents.push(OpenDocument {
                                title: name,
                                source: None,
                                path: Some(opened_path),
                                view: DocumentView::PendingProtein(
                                    vec![*record],
                                    ProteinOrigin::File,
                                ),
                            });
                        }
                        Ok(Opened::Imported(source, proteins)) => {
                            let existing = this.documents.iter().position(|item| {
                                item.source.as_ref().is_some_and(|open| {
                                    open.path == source.path
                                        && open.revision == source.revision
                                        && open.reference_revision == source.reference_revision
                                        && open.reference_index_revision
                                            == source.reference_index_revision
                                        && open.index_revision == source.index_revision
                                })
                            });
                            if let Some(index) = existing {
                                this.selected = Some(index);
                                cx.notify();
                                return;
                            }
                            let view = match proteins {
                                Ok(records) if !records.is_empty() => {
                                    DocumentView::PendingProtein(records, ProteinOrigin::File)
                                }
                                Ok(_) => DocumentView::File,
                                Err(error) => {
                                    this.status = Some(error.to_string());
                                    DocumentView::File
                                }
                            };
                            let open = OpenDocument {
                                title: filename(&source.path),
                                path: Some(source.path.clone()),
                                source: Some(Arc::from(source)),
                                view,
                            };
                            let replaced = if matches!(open.view, DocumentView::File) {
                                this.documents.iter().position(|old| {
                                    matches!(old.view, DocumentView::File) && old.path == open.path
                                })
                            } else {
                                None
                            };
                            if let Some(index) = replaced {
                                this.documents[index] = open;
                                this.selected = Some(index);
                            } else {
                                this.selected = Some(this.documents.len());
                                this.documents.push(open);
                            }
                        }
                        Err(e) => this.status = Some(format!("{name} — {e}")),
                    }
                }
                cx.notify();
            });
        })
        .detach();
    }

    fn open_as_protein(&mut self, _: &ClickEvent, _: &mut Window, cx: &mut Context<Self>) {
        let Some(index) = self.selected.filter(|_| self.cancel.is_none()) else {
            return;
        };
        let Some(source) = self.documents[index].source.clone() else {
            return;
        };
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        self.status = Some("Opening protein records…".into());
        let job = cx
            .background_executor()
            .spawn(async move { read_proteins(&source, LoadMode::ExplicitFasta, &cancel) });
        cx.spawn(async move |entity, cx| {
            let result = job.await;
            let _ = entity.update(cx, |this, cx| {
                let canceled = this
                    .cancel
                    .take()
                    .is_some_and(|flag| flag.load(Ordering::Relaxed));
                this.status = None;
                if !canceled {
                    match result {
                        Ok(records) if !records.is_empty() => {
                            this.documents[index].view =
                                DocumentView::PendingProtein(records, ProteinOrigin::File);
                        }
                        Ok(_) => this.status = Some("The file contains no protein records.".into()),
                        Err(error) => this.status = Some(error.to_string()),
                    }
                }
                cx.notify();
            });
        })
        .detach();
    }

    fn open_reference(&mut self, reference: Arc<ReferenceRecord>, cx: &mut Context<Self>) {
        match as_protein(&reference) {
            Ok(record) => {
                self.lookup = None;
                let title = format!("{} · {}", reference.accession, reference.name);
                self.open_records(title, vec![record], ProteinOrigin::Reference(reference), cx);
            }
            Err(error) => self.status = Some(error.to_string()),
        }
    }

    fn open_records(
        &mut self,
        title: String,
        records: Vec<ProteinRecord>,
        origin: ProteinOrigin,
        cx: &mut Context<Self>,
    ) {
        self.selected = Some(self.documents.len());
        self.documents.push(OpenDocument {
            title,
            source: None,
            path: None,
            view: DocumentView::PendingProtein(records, origin),
        });
        cx.notify();
    }

    fn prepare_document(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(index) = self.selected else { return };
        let view = &mut self.documents[index].view;
        if let DocumentView::PendingStructure(path) = view {
            let path = path.take();
            *view = DocumentView::Structure(cx.new(|cx| {
                let mut panel = StructurePanel::new(window, cx);
                if let Some(path) = path {
                    panel.load_path(path, cx);
                }
                panel
            }));
        } else if let DocumentView::PendingProtein(records, origin) = view {
            let records = std::mem::take(records);
            let origin = std::mem::take(origin);
            let entity = cx.new(|cx| ProteinDocument::new(records, origin, window, cx));
            cx.subscribe(&entity, |this, _, event: &ProteinExtracted, cx| {
                this.open_records(
                    event.0.name.clone(),
                    vec![event.0.as_ref().clone()],
                    ProteinOrigin::File,
                    cx,
                );
            })
            .detach();
            cx.subscribe(&entity, |this, _, event: &ProteinOpened, cx| {
                this.open_reference(event.0.clone(), cx);
            })
            .detach();
            *view = DocumentView::Protein(entity);
        }
    }

    fn sidebar(&self, cx: &Context<Self>) -> impl IntoElement {
        let rows = std::iter::once(
            ui::sidebar_row(
                "lookup-protein",
                "Look up protein…",
                self.lookup.is_some(),
                cx.listener(|this, _, window, cx| this.show_lookup(window, cx)),
                cx,
            )
            .into_any_element(),
        )
        .chain(self.documents.iter().enumerate().map(|(index, doc)| {
            ui::sidebar_row(
                ("file", index),
                doc.title.clone(),
                self.lookup.is_none() && self.selected == Some(index),
                cx.listener(move |this, _, _, cx| {
                    this.selected = Some(index);
                    this.lookup = None;
                    cx.notify();
                }),
                cx,
            )
            .into_any_element()
        }));
        ui::sidebar("files", "Files", rows, cx)
    }

    fn open_coding_sequences(
        &mut self,
        _: &ClickEvent,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        let Some(index) = self.selected else { return };
        let Some(source) = self.documents[index].source.clone() else {
            return;
        };
        let entity = cx.new(|cx| CodingSequences::new(source, window, cx));
        cx.subscribe(&entity, |this, _, event: &OpenTranslatedProtein, cx| {
            let record = event.0.record.clone();
            this.open_records(
                record.name.clone(),
                vec![record],
                ProteinOrigin::Coding(event.0.clone()),
                cx,
            );
        })
        .detach();
        self.documents[index].view = DocumentView::Coding(entity);
        cx.notify();
    }
}

impl Drop for Workbench {
    fn drop(&mut self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
    }
}

fn file_prompt(prompt: Option<SharedString>) -> PathPromptOptions {
    PathPromptOptions {
        files: true,
        directories: false,
        multiple: false,
        prompt,
    }
}

fn document(doc: Arc<Document>, cx: &Context<Workbench>) -> impl IntoElement {
    let name = filename(&doc.path);
    if doc.format != Format::Fasta {
        let metadata = format!("{} · {} bytes", doc.format.name(), doc.bytes);
        let actions = div().when(doc.has_coding_sequences, |actions| {
            actions.child(ui::action_button(
                "open-coding-sequences",
                "Translate coding sequences…",
                cx.listener(Workbench::open_coding_sequences),
                cx,
            ))
        });
        return ui::document_pane(name, metadata, actions, cx).into_any_element();
    }
    let record_count = doc.records.len();
    let metadata = format!("{record_count} records · {} bytes", doc.bytes);

    let records = ui::two_column_table(
        "records",
        ["Record", "Length (symbols)"],
        record_count,
        move |index| {
            let record = &doc.records[index];
            (
                record.header.clone().into(),
                record.length.to_string().into(),
            )
        },
        cx,
    );
    let open_as_protein = ui::action_button(
        "open-as-protein",
        "Open as protein",
        cx.listener(Workbench::open_as_protein),
        cx,
    );
    ui::document_pane(
        name,
        metadata,
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .child(div().pb(px(10.)).child(open_as_protein))
            .child(records),
        cx,
    )
    .into_any_element()
}

impl Render for Workbench {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        self.prepare_document(window, cx);
        let selected = self.selected.map(|index| &self.documents[index]);
        let path = selected
            .and_then(|doc| doc.path.as_ref())
            .map(|path| path.display().to_string().into());

        ui::surface(cx)
            .size_full()
            .flex()
            .flex_col()
            .track_focus(&self.focus)
            .on_action(cx.listener(Self::open))
            .on_action(cx.listener(Self::open_cram_with_reference))
            .on_action(cx.listener(Self::lookup_protein))
            .on_action(cx.listener(Self::lookup_structure))
            .when_some(self.status.clone(), |pane, message| {
                pane.child(ui::status_bar(message, cx).when_some(
                    self.cancel.clone(),
                    |bar, cancel| {
                        bar.child(ui::action_button(
                            "cancel",
                            "Cancel",
                            move |_, _, _| cancel.store(true, Ordering::Relaxed),
                            cx,
                        ))
                    },
                ))
            })
            .child(
                div()
                    .flex()
                    .flex_1()
                    .min_h_0()
                    .child(self.sidebar(cx))
                    .map(|workspace| {
                        if let Some(lookup) = &self.lookup {
                            workspace.child(ui::document_pane(
                                "Look up protein",
                                "",
                                lookup.clone(),
                                cx,
                            ))
                        } else {
                            workspace.when_some(selected, |workspace, doc| match &doc.view {
                                DocumentView::Protein(protein) => workspace.child(protein.clone()),
                                DocumentView::Structure(structure) => workspace.child(
                                    ui::document_pane(doc.title.clone(), "", structure.clone(), cx),
                                ),
                                DocumentView::Coding(coding) => workspace.child(ui::document_pane(
                                    doc.title.clone(),
                                    "",
                                    coding.clone(),
                                    cx,
                                )),
                                _ => workspace
                                    .when_some(doc.source.clone(), |workspace, source| {
                                        workspace.child(document(source, cx))
                                    }),
                            })
                        }
                    }),
            )
            .child(ui::bottom_bar(path, cx))
    }
}
