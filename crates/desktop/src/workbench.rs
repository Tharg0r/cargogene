use crate::{
    protein_document::{ProteinDocument, ProteinExtracted},
    ui,
};
use cargogene_import::{Document, Format, Limits, import, import_cram};
use cargogene_protein::ProteinRecord;
use cargogene_protein_workbench::{LoadMode, read_proteins};
use gpui::prelude::FluentBuilder;
use gpui::*;
use std::{
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

actions!(cargogene, [Open, OpenCramWithReference]);

pub struct Workbench {
    focus: FocusHandle,
    documents: Vec<OpenDocument>,
    selected: Option<usize>,
    picking: bool,
    cancel: Option<Arc<AtomicBool>>,
    status: Option<String>,
}

struct OpenDocument {
    title: String,
    source: Option<Arc<Document>>,
    view: DocumentView,
}

enum DocumentView {
    File,
    PendingProtein(Vec<ProteinRecord>),
    Protein(Entity<ProteinDocument>),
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
        }
    }

    fn open(&mut self, _: &Open, _: &mut Window, cx: &mut Context<Self>) {
        self.pick_file(false, cx);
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
        let name = filename(&path);
        self.status = Some(format!("Opening {name}…"));
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        let job = cx.background_executor().spawn(async move {
            let limits = Limits::default();
            let source = match reference {
                Some(reference) => import_cram(&path, &reference, limits, &cancel),
                None => import(&path, limits, &cancel),
            }?;
            let proteins = read_proteins(&source, LoadMode::Declared, &cancel);
            Ok::<_, std::io::Error>((source, proteins))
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
                        Ok((source, proteins)) => {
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
                                    DocumentView::PendingProtein(records)
                                }
                                Ok(_) => DocumentView::File,
                                Err(error) => {
                                    this.status = Some(error.to_string());
                                    DocumentView::File
                                }
                            };
                            let index = this.documents.len();
                            this.documents.push(OpenDocument {
                                title: filename(&source.path),
                                source: Some(Arc::new(source)),
                                view,
                            });
                            this.selected = Some(index);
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
                            this.documents[index].view = DocumentView::PendingProtein(records);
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

    fn open_records(&mut self, title: String, records: Vec<ProteinRecord>, cx: &mut Context<Self>) {
        self.selected = Some(self.documents.len());
        self.documents.push(OpenDocument {
            title,
            source: None,
            view: DocumentView::PendingProtein(records),
        });
        cx.notify();
    }

    fn prepare_document(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(index) = self.selected else { return };
        let view = &mut self.documents[index].view;
        if let DocumentView::PendingProtein(records) = view {
            let records = std::mem::take(records);
            let entity = cx.new(|cx| ProteinDocument::new(records, window, cx));
            cx.subscribe(&entity, |this, _, event: &ProteinExtracted, cx| {
                this.open_records(event.0.name.clone(), vec![event.0.clone()], cx);
            })
            .detach();
            *view = DocumentView::Protein(entity);
        }
    }

    fn sidebar(&self, cx: &Context<Self>) -> impl IntoElement {
        let rows = self.documents.iter().enumerate().map(|(index, doc)| {
            ui::sidebar_row(
                ("file", index),
                doc.title.clone(),
                self.selected == Some(index),
                cx.listener(move |this, _, _, cx| {
                    this.selected = Some(index);
                    cx.notify();
                }),
                cx,
            )
        });
        ui::sidebar("files", "Files", rows, cx)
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
        return ui::document_pane(name, metadata, div(), cx).into_any_element();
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
            .and_then(|doc| doc.source.as_ref())
            .map(|source| source.path.display().to_string().into());

        ui::surface(cx)
            .size_full()
            .flex()
            .flex_col()
            .track_focus(&self.focus)
            .on_action(cx.listener(Self::open))
            .on_action(cx.listener(Self::open_cram_with_reference))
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
                    .when_some(selected, |workspace, doc| match &doc.view {
                        DocumentView::Protein(protein) => workspace.child(protein.clone()),
                        _ => workspace.when_some(doc.source.clone(), |workspace, source| {
                            workspace.child(document(source, cx))
                        }),
                    }),
            )
            .child(ui::bottom_bar(path, cx))
    }
}
