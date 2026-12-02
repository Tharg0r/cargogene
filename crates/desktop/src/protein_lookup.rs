use crate::ui;
use cargogene_protein_reference::{
    Client, Database, Error, ProteinRecord as ReferenceRecord, SearchHit,
};
use gpui::{
    component::{
        ActiveTheme,
        input::{Input, InputEvent, InputState},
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

pub struct ProteinLookup {
    database: Database,
    input: Entity<InputState>,
    output: Option<Output>,
    status: Option<String>,
    cancel: Option<Arc<AtomicBool>>,
    overlay: bool,
    _input: Subscription,
}

pub enum LookupEvent {
    Open(Arc<ReferenceRecord>),
    Overlay(Arc<ReferenceRecord>),
    Close,
}

impl EventEmitter<LookupEvent> for ProteinLookup {}

enum Request {
    Accession(Database, String),
    Search(String),
}

enum Output {
    Record(Arc<ReferenceRecord>),
    Hits(Vec<SearchHit>),
}

pub fn reference_client() -> Result<Client, Error> {
    Client::new(cache_directory())
}

fn cache_directory() -> PathBuf {
    dirs::cache_dir()
        .unwrap_or_else(std::env::temp_dir)
        .join("cargogene")
        .join("protein-reference")
}

impl ProteinLookup {
    pub fn new(overlay: bool, window: &mut Window, cx: &mut Context<Self>) -> Self {
        let input =
            cx.new(|cx| InputState::new(window, cx).placeholder("Public database identifier"));
        let subscription = cx.subscribe(&input, |this, _, event, cx| {
            if matches!(event, InputEvent::PressEnter { .. }) {
                this.lookup(cx);
            }
        });
        Self {
            database: Database::UniProt,
            input,
            output: None,
            status: None,
            cancel: None,
            overlay,
            _input: subscription,
        }
    }

    fn lookup(&mut self, cx: &mut Context<Self>) {
        let identifier = self.input.read(cx).value().trim().to_owned();
        self.run(Request::Accession(self.database, identifier), cx);
    }

    fn run(&mut self, request: Request, cx: &mut Context<Self>) {
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        self.output = None;
        self.status = Some("Retrieving public data…".into());
        let pending = cancel.clone();
        let task = cx.background_executor().spawn(async move {
            let client = reference_client()?;
            match request {
                Request::Accession(database, accession) => client
                    .lookup(database, &accession, &pending)
                    .map(|record| Output::Record(Arc::new(record))),
                Request::Search(query) => client.search_uniprot(&query, &pending).map(Output::Hits),
            }
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if cancel.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                match result {
                    Ok(output) => {
                        this.output = Some(output);
                        this.status = None;
                    }
                    Err(error) => this.status = Some(error.to_string()),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn cancel(&mut self, cx: &mut Context<Self>) {
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        self.status = None;
        cx.notify();
    }

    fn details(&self, cx: &Context<Self>) -> AnyElement {
        match self.output.as_ref() {
            Some(Output::Hits(hits)) => div()
                .id("uniprot-hits")
                .overflow_y_scroll()
                .min_h_0()
                .flex()
                .flex_col()
                .gap(px(4.))
                .when(hits.is_empty(), |pane| pane.child("No matching proteins."))
                .children(hits.iter().map(|hit| {
                    let accession = hit.accession.clone();
                    let details = format!(
                        "{} · {}{}",
                        accession,
                        hit.organism.as_deref().unwrap_or("Organism unavailable"),
                        hit.length
                            .map_or_else(String::new, |length| format!(" · {length} aa")),
                    );
                    div()
                        .flex()
                        .items_center()
                        .gap(px(12.))
                        .py(px(6.))
                        .border_b_1()
                        .border_color(cx.theme().border)
                        .child(
                            div()
                                .min_w_0()
                                .flex_1()
                                .child(div().child(hit.name.clone()))
                                .child(
                                    div().text_color(cx.theme().muted_foreground).child(details),
                                ),
                        )
                        .child(ui::action_button(
                            SharedString::from(format!("open-hit-{accession}")),
                            "Select",
                            cx.listener(move |this, _, _, cx| {
                                this.run(
                                    Request::Accession(Database::UniProt, accession.clone()),
                                    cx,
                                );
                            }),
                            cx,
                        ))
                }))
                .into_any_element(),
            Some(Output::Record(record)) => {
                let open = record.clone();
                let overlay = record.clone();
                div()
                    .flex()
                    .flex_col()
                    .gap(px(8.))
                    .child(
                        div()
                            .font_weight(FontWeight::SEMIBOLD)
                            .child(record.name.clone()),
                    )
                    .child(format!(
                        "{} · {} · {} aa · {} features",
                        record.database.name(),
                        record.accession,
                        record.sequence.len(),
                        record.features.len()
                    ))
                    .when_some(record.organism.clone(), |pane, organism| {
                        pane.child(organism)
                    })
                    .children(
                        record
                            .warnings
                            .iter()
                            .map(|warning| div().child(warning.clone())),
                    )
                    .child(
                        div()
                            .flex()
                            .gap(px(6.))
                            .child(ui::action_button(
                                "lookup-open",
                                "Open protein",
                                cx.listener(move |_, _, _, cx| {
                                    cx.emit(LookupEvent::Open(open.clone()))
                                }),
                                cx,
                            ))
                            .when(self.overlay, |pane| {
                                pane.child(ui::action_button(
                                    "lookup-overlay",
                                    "Add to current protein",
                                    cx.listener(move |_, _, _, cx| {
                                        cx.emit(LookupEvent::Overlay(overlay.clone()))
                                    }),
                                    cx,
                                ))
                            }),
                    )
                    .into_any_element()
            }
            None => div().into_any_element(),
        }
    }
}

impl Drop for ProteinLookup {
    fn drop(&mut self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
    }
}

impl Render for ProteinLookup {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .flex()
            .flex_col()
            .min_h_0()
            .gap(px(8.))
            .py(px(8.))
            .child(
                div()
                    .flex()
                    .items_center()
                    .gap(px(6.))
                    .children(
                        [Database::UniProt, Database::Ensembl]
                            .into_iter()
                            .map(|database| {
                                ui::tab_button(
                                    database.name(),
                                    database.name(),
                                    self.database == database,
                                    cx.listener(move |this, _, _, cx| {
                                        this.cancel(cx);
                                        this.database = database;
                                        this.output = None;
                                        cx.notify();
                                    }),
                                    cx,
                                )
                            }),
                    )
                    .child(div().flex_1())
                    .child(ui::action_button(
                        "close-lookup",
                        "Close",
                        cx.listener(|this, _, _, cx| {
                            this.cancel(cx);
                            cx.emit(LookupEvent::Close);
                        }),
                        cx,
                    )),
            )
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap(px(6.))
                    .items_center()
                    .child(
                        div()
                            .flex_1()
                            .min_w(px(180.))
                            .child(Input::new(&self.input).cleanable(true)),
                    )
                    .child(ui::action_button(
                        "lookup-id",
                        "Look up ID",
                        cx.listener(|this, _, _, cx| this.lookup(cx)),
                        cx,
                    ))
                    .when(self.database == Database::UniProt, |pane| {
                        pane.child(ui::action_button(
                            "lookup-search",
                            "Search names",
                            cx.listener(|this, _, _, cx| {
                                let text = this.input.read(cx).value().trim().to_owned();
                                this.run(Request::Search(text), cx);
                            }),
                            cx,
                        ))
                    }),
            )
            .when_some(self.status.clone(), |pane, message| {
                pane.child(
                    ui::status_bar(message, cx).when(self.cancel.is_some(), |bar| {
                        bar.child(ui::action_button(
                            "lookup-cancel",
                            "Cancel",
                            cx.listener(|this, _, _, cx| this.cancel(cx)),
                            cx,
                        ))
                    }),
                )
            })
            .child(self.details(cx))
    }
}
