//! Inspect a local BLASTP report and jump to a query span.

use crate::ui;
use cargogene_protein::{ProteinRecord, ResidueRange};
use cargogene_protein_workbench::{BlastReport, read_blastp};
use gpui::{
    component::{
        ActiveTheme, Selectable,
        button::{Button, ButtonVariants},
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

pub(super) struct HomologyPick(pub ResidueRange);

pub(super) struct HomologyView {
    record_index: Option<usize>,
    query_epoch: u64,
    query: Option<ProteinRecord>,
    report: Option<Arc<BlastReport>>,
    selected: Option<usize>,
    cancel: Option<Arc<AtomicBool>>,
    status: Option<String>,
    show_source: bool,
}

impl EventEmitter<HomologyPick> for HomologyView {}

impl Drop for HomologyView {
    fn drop(&mut self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
    }
}

impl HomologyView {
    pub(super) fn new(_cx: &mut Context<Self>) -> Self {
        Self {
            record_index: None,
            query_epoch: 0,
            query: None,
            report: None,
            selected: None,
            cancel: None,
            status: None,
            show_source: false,
        }
    }

    pub(super) fn set_query(
        &mut self,
        index: usize,
        query: Option<ProteinRecord>,
        cx: &mut Context<Self>,
    ) {
        let same = match (&self.query, &query) {
            (None, None) => true,
            (Some(current), Some(query)) => {
                current.name == query.name
                    && current.accession == query.accession
                    && current.sequence == query.sequence
            }
            _ => false,
        };
        if same && self.record_index == Some(index) {
            return;
        }
        self.stop();
        self.record_index = Some(index);
        self.query_epoch = self.query_epoch.wrapping_add(1);
        self.query = query.map(|query| {
            let mut active = ProteinRecord::new(query.name, query.sequence);
            active.accession = query.accession;
            active
        });
        self.report = None;
        self.selected = None;
        self.show_source = false;
        cx.notify();
    }

    fn stop(&mut self) {
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        self.status = None;
    }

    fn choose(&mut self, cx: &mut Context<Self>) {
        let picker = cx.prompt_for_paths(PathPromptOptions {
            files: true,
            directories: false,
            multiple: false,
            prompt: Some("Select standard BLASTP tabular results".into()),
        });
        let epoch = self.query_epoch;
        cx.spawn(async move |entity, cx| {
            let result = picker
                .await
                .map_err(|error| error.to_string())
                .and_then(|value| value.map_err(|error| error.to_string()));
            let _ = entity.update(cx, |this, cx| {
                if this.query_epoch != epoch {
                    return;
                }
                match result {
                    Ok(Some(paths)) => {
                        if let Some(path) = paths.into_iter().next() {
                            this.load(path, cx);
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

    fn load(&mut self, path: PathBuf, cx: &mut Context<Self>) {
        let Some(query) = self.query.clone() else {
            return;
        };
        self.stop();
        self.status = Some("Reading BLASTP results…".into());
        let request = Arc::new(AtomicBool::new(false));
        let cancel = request.clone();
        self.cancel = Some(request.clone());
        let job = cx.background_executor().spawn(async move {
            read_blastp(&path, &query, &cancel)
                .map(Arc::new)
                .map_err(|error| error.to_string())
        });
        cx.spawn(async move |entity, cx| {
            let result = job.await;
            let _ = entity.update(cx, |this, cx| {
                if request.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                this.status = None;
                match result {
                    Ok(report) => {
                        this.selected = None;
                        this.report = Some(report);
                    }
                    Err(error) => this.status = Some(error),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn results(&self, report: Arc<BlastReport>, cx: &mut Context<Self>) -> Div {
        let title = report
            .path
            .file_name()
            .unwrap_or_else(|| report.path.as_os_str())
            .to_string_lossy()
            .into_owned();
        let count = report.hits.len();
        let skipped = report.skipped_rows;
        let selected = self.selected;
        let message = if skipped > 0 {
            format!("{title} · {count} alignments · {skipped} rows for other queries")
        } else {
            format!("{title} · {count} alignments")
        };
        let source_report = report.clone();
        let source = self.show_source.then(|| {
            let path = source_report.path.display().to_string();
            let file_hash = hex(source_report.file_revision);
            let protein_hash = hex(source_report.query_revision);
            div().flex().flex_col().gap(px(3.0)).text_color(cx.theme().muted_foreground)
                .child(path)
                .child("BLASTP standard tabular format")
                .child(format!("File SHA-256 {file_hash}"))
                .child(format!("Open protein at import · SHA-256 {protein_hash}"))
                .child("Query ID and bounds were checked. This format does not include the aligned sequences.")
        });
        let inspected = selected
            .and_then(|selected| report.hits.get(selected))
            .map(|hit| {
                let query = hit.query_span;
                let subject_start = hit.subject_span.start + 1;
                let subject_end = hit.subject_span.end;
                let details = format!(
                    "{} · Query {} · Subject {subject_start}–{subject_end}",
                    hit.subject_id, query
                );
                let metrics = format!(
                    "Query ID {} · {} alignment columns · {} mismatches · {} gap openings · {:.1} bits · Row {}",
                    hit.query_id,
                    hit.alignment_length,
                    hit.mismatches,
                    hit.gap_openings,
                    hit.bit_score,
                    hit.source_line
                );
                div()
                    .flex()
                    .flex_col()
                    .gap(px(4.0))
                    .pt(px(4.0))
                    .child(
                        div()
                            .flex()
                            .flex_wrap()
                            .justify_between()
                            .items_center()
                            .gap(px(4.0))
                            .child(details)
                            .child(ui::action_button(
                                "locate-blastp-span",
                                "Show query span",
                                cx.listener(move |_, _, _, cx| cx.emit(HomologyPick(query))),
                                cx,
                            )),
                    )
                    .child(div().text_color(cx.theme().muted_foreground).child(metrics))
            });
        div()
            .flex()
            .flex_col()
            .gap(px(4.0))
            .pt(px(6.0))
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .justify_between()
                    .items_center()
                    .gap(px(4.0))
                    .child(div().text_color(cx.theme().muted_foreground).child(message))
                    .child(ui::action_button(
                        "blastp-source",
                        if self.show_source {
                            "Hide source"
                        } else {
                            "Source"
                        },
                        cx.listener(|this, _, _, cx| {
                            this.show_source = !this.show_source;
                            cx.notify();
                        }),
                        cx,
                    )),
            )
            .when_some(source, |pane, source| pane.child(source))
            .when(count > 0, |pane| {
                pane.child(
                    div()
                        .text_size(px(12.0))
                        .text_color(cx.theme().muted_foreground)
                        .child("Spans use the reported query ID and residue coordinates."),
                )
            })
            .when(count > 0, |pane| {
                let view = cx.entity().downgrade();
                pane.child(columns(
                    "Subject",
                    "Query span",
                    "Identity",
                    "E-value",
                    true,
                    cx,
                ))
                .child(
                    uniform_list("blastp-hits", count, move |range, _, app| {
                        range
                            .map(|index| {
                                let hit = &report.hits[index];
                                let view = view.clone();
                                Button::new(("blastp-hit", index))
                                    .ghost()
                                    .selected(selected == Some(index))
                                    .w_full()
                                    .h(px(28.0))
                                    .px(px(0.0))
                                    .accessibility_label(format!(
                                        "{} · Query {}",
                                        hit.subject_id, hit.query_span
                                    ))
                                    .child(columns(
                                        hit.subject_id.clone(),
                                        hit.query_span.to_string(),
                                        format!("{:.1}%", hit.percent_identity),
                                        format!("{:.2e}", hit.evalue),
                                        false,
                                        app,
                                    ))
                                    .on_click(move |_, _, app| {
                                        let _ = view.update(app, |this, cx| {
                                            this.selected = Some(index);
                                            cx.notify();
                                        });
                                    })
                            })
                            .collect()
                    })
                    .h(px((count.min(8) * 28) as f32)),
                )
            })
            .when_some(inspected, |pane, inspected| pane.child(inspected))
    }
}

impl Render for HomologyView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .id("homology-view")
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .min_w_0()
            .overflow_y_scroll()
            .gap(px(4.0))
            .py(px(8.0))
            .when(self.query.is_some(), |pane| {
                pane.child(
                    div()
                        .flex()
                        .flex_wrap()
                        .gap(px(6.0))
                        .child(ui::action_button(
                            "open-blastp-results",
                            "Open BLASTP results…",
                            cx.listener(|this, _, _, cx| this.choose(cx)),
                            cx,
                        ))
                        .when(self.cancel.is_some(), |pane| {
                            pane.child(ui::action_button(
                                "cancel-blastp-import",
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
            .when_some(self.status.clone(), |pane, status| {
                pane.child(ui::status_bar(status, cx))
            })
            .when_some(self.report.clone(), |pane, report| {
                pane.child(self.results(report, cx))
            })
    }
}

fn columns(
    subject: impl Into<SharedString>,
    span: impl Into<SharedString>,
    identity: impl Into<SharedString>,
    evalue: impl Into<SharedString>,
    heading: bool,
    cx: &App,
) -> Div {
    div()
        .h(px(28.0))
        .flex()
        .items_center()
        .gap(px(6.0))
        .px(px(6.0))
        .min_w_0()
        .border_b_1()
        .border_color(cx.theme().border)
        .when(heading, |row| row.text_color(cx.theme().muted_foreground))
        .child(div().flex_1().min_w_0().truncate().child(subject.into()))
        .child(div().w(px(90.0)).truncate().child(span.into()))
        .child(div().w(px(61.0)).truncate().child(identity.into()))
        .child(div().w(px(69.0)).truncate().child(evalue.into()))
}

fn hex(bytes: [u8; 32]) -> String {
    use std::fmt::Write as _;
    let mut output = String::with_capacity(64);
    for value in bytes {
        let _ = write!(output, "{value:02x}");
    }
    output
}
