use crate::ui;
use cargogene_protein::{ProteinFeature, ProteinRecord, ProteinSequence, ResidueRange};
use cargogene_protein_workbench::{
    Comparison, ComparisonMethod, DotPlot, LoadMode, column_logo, compare, dot_plot, read_proteins,
    transfer_annotations,
};
use gpui::{
    component::{
        ActiveTheme,
        input::{Input, InputState},
    },
    prelude::FluentBuilder,
    *,
};
use std::{
    io,
    path::PathBuf,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

pub(super) struct CompareView {
    records: Vec<ProteinRecord>,
    imported: Vec<ProteinRecord>,
    selected: Vec<usize>,
    reference: Option<(usize, String, ProteinSequence)>,
    column: Entity<InputState>,
    active_column: usize,
    result: Option<Output>,
    status: Option<String>,
    cancel: Option<Arc<AtomicBool>>,
    show_candidates: bool,
}

pub(super) struct ComparePick(pub ResidueRange);
pub(super) struct ApplyTransfer(pub ProteinSequence, pub Vec<ProteinFeature>);

impl EventEmitter<ComparePick> for CompareView {}
impl EventEmitter<ApplyTransfer> for CompareView {}

#[derive(Clone, Copy)]
enum Operation {
    Alignment(ComparisonMethod),
    SelfDotPlot,
    PairDotPlot,
}

enum Output {
    Alignment(Arc<Comparison>, Arc<[ProteinFeature]>),
    DotPlot(Arc<DotPlot>),
    Loaded(Vec<ProteinRecord>),
}

impl CompareView {
    pub fn new(window: &mut Window, cx: &mut Context<Self>) -> Self {
        Self {
            records: Vec::new(),
            imported: Vec::new(),
            selected: Vec::new(),
            reference: None,
            column: cx.new(|cx| InputState::new(window, cx).placeholder("Alignment column")),
            active_column: 0,
            result: None,
            status: None,
            cancel: None,
            show_candidates: true,
        }
    }

    pub fn set_input(
        &mut self,
        index: usize,
        active: ProteinRecord,
        records: Vec<ProteinRecord>,
        cx: &mut Context<Self>,
    ) {
        let next = (index, active.name, active.sequence);
        if self.reference.as_ref() != Some(&next) {
            self.stop();
            self.reference = Some(next);
            self.result = None;
            self.selected.clear();
            self.show_candidates = true;
        }
        if self.records != records {
            self.records = records;
            self.selected.clear();
        }
        cx.notify();
    }

    fn candidates(&self) -> impl Iterator<Item = &ProteinRecord> + Clone {
        self.records.iter().chain(&self.imported)
    }

    fn load_candidates(&mut self, _: &ClickEvent, _: &mut Window, cx: &mut Context<Self>) {
        let picker = cx.prompt_for_paths(PathPromptOptions {
            files: true,
            directories: false,
            multiple: false,
            prompt: Some("Select a protein FASTA file".into()),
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
                            this.job(move |cancel| load_fasta(path, cancel), cx);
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

    fn run(&mut self, operation: Operation, cx: &mut Context<Self>) {
        let Some((_, name, sequence)) = self.reference.clone() else {
            return;
        };
        let donors = self
            .candidates()
            .enumerate()
            .filter(|(index, _)| self.selected.contains(index))
            .map(|(_, record)| record);
        let annotations = if matches!(
            operation,
            Operation::Alignment(ComparisonMethod::Global | ComparisonMethod::Local)
        ) {
            donors
                .clone()
                .next()
                .map(|record| record.features.clone())
                .unwrap_or_default()
        } else {
            Vec::new()
        };
        let mut selected = donors.map(|record| (record.name.clone(), record.sequence.clone()));
        let mut records = vec![(name, sequence)];
        match operation {
            Operation::Alignment(ComparisonMethod::Multiple) => records.extend(&mut selected),
            Operation::PairDotPlot | Operation::Alignment(_) => records.extend(selected.next()),
            Operation::SelfDotPlot => {}
        }
        drop(selected);
        self.result = None;
        self.job(
            move |cancel| match operation {
                Operation::Alignment(method) => compare(method, &records, cancel).map(|result| {
                    let transfer = transfer_annotations(&result, &annotations);
                    Output::Alignment(Arc::new(result), transfer.into())
                }),
                Operation::SelfDotPlot | Operation::PairDotPlot => {
                    let first = &records[0].1;
                    let second = records.get(1).map_or(first, |(_, sequence)| sequence);
                    dot_plot(first, second, cancel).map(|plot| Output::DotPlot(Arc::new(plot)))
                }
            },
            cx,
        );
    }

    fn stop(&mut self) {
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        self.status = None;
    }

    fn job(
        &mut self,
        operation: impl FnOnce(&AtomicBool) -> io::Result<Output> + Send + 'static,
        cx: &mut Context<Self>,
    ) {
        self.stop();
        let wait = Arc::new(AtomicBool::new(false));
        self.cancel = Some(wait.clone());
        self.status = Some("Running comparison…".into());
        let marker = wait.clone();
        let task = cx
            .background_executor()
            .spawn(async move { operation(&wait) });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if marker.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                this.status = None;
                match result {
                    Ok(Output::Loaded(records)) => {
                        this.imported = records;
                        this.selected.clear();
                        this.show_candidates = true;
                    }
                    Ok(output) => {
                        this.active_column = 0;
                        this.result = Some(output);
                        this.show_candidates = false;
                    }
                    Err(error) => this.status = Some(error.to_string()),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn toggle_candidate(&mut self, index: usize, cx: &mut Context<Self>) {
        if let Some(position) = self.selected.iter().position(|&selected| selected == index) {
            self.selected.remove(position);
        } else if self.selected.len() < 127 {
            self.selected.push(index);
        }
        cx.notify();
    }

    fn choose_column(&mut self, comparison: &Comparison, cx: &mut Context<Self>) {
        let Some(column) = self
            .column
            .read(cx)
            .value()
            .trim()
            .parse::<usize>()
            .ok()
            .and_then(|column| column.checked_sub(1))
            .filter(|&column| column < comparison.consensus.len())
        else {
            self.status = Some("Enter an alignment column in range.".into());
            cx.notify();
            return;
        };
        self.status = None;
        self.active_column = column;
        cx.notify();
    }

    fn alignment(
        &self,
        comparison: &Arc<Comparison>,
        transfer: &Arc<[ProteinFeature]>,
        cx: &Context<Self>,
    ) -> Div {
        let start = self.active_column.saturating_sub(14);
        let end = (start + 51).min(comparison.consensus.len());
        let column = self.active_column;
        let selected = comparison
            .rows
            .first()
            .and_then(|row| row.offsets.get(column))
            .copied()
            .flatten();
        let go_result = comparison.clone();
        let metric =
            |name, value: Option<f64>| value.map(|value| format!("{name} {:.1}%", value * 100.0));
        let metadata = [
            Some(comparison.engine.clone()),
            metric("Identity", comparison.identity),
            metric("Similarity", comparison.similarity),
            comparison.score.map(|score| format!("Score {score}")),
        ]
        .into_iter()
        .flatten()
        .collect::<Vec<_>>()
        .join(" · ");
        let consensus =
            String::from_utf8_lossy(&comparison.consensus[start.min(end)..end]).into_owned();
        let can_select = column < comparison.consensus.len();
        div()
            .flex()
            .flex_col()
            .gap(px(8.))
            .min_h_0()
            .child(
                div()
                    .text_color(cx.theme().muted_foreground)
                    .child(metadata),
            )
            .when(!can_select, |pane| {
                pane.child("The alignment found no matching columns.")
            })
            .when(can_select, |pane| {
                pane.child(
                    div()
                        .flex()
                        .flex_wrap()
                        .gap(px(6.))
                        .items_center()
                        .child(div().w(px(150.)).child(Input::new(&self.column)))
                        .child(ui::action_button(
                            "goto-column",
                            "Go to column",
                            cx.listener(move |this, _, _, cx| this.choose_column(&go_result, cx)),
                            cx,
                        ))
                        .when_some(selected, |pane, residue| {
                            pane.child(ui::action_button(
                                "show-residue",
                                "Show in sequence",
                                cx.listener(move |_, _, _, cx| {
                                    if let Some(range) = ResidueRange::single(residue) {
                                        cx.emit(ComparePick(range));
                                    }
                                }),
                                cx,
                            ))
                        }),
                )
                .child(div().text_color(cx.theme().muted_foreground).child(format!(
                    "Columns {}–{end} of {} · Focus {} · Conservation {:.0}%",
                    start + 1,
                    comparison.consensus.len(),
                    column + 1,
                    comparison.conservation[column] * 100.0,
                )))
                .when_some(
                    self.reference.as_ref().filter(|_| !transfer.is_empty()),
                    |pane, (_, _, sequence)| {
                        let sequence = sequence.clone();
                        let transfer = transfer.clone();
                        pane.child(
                            div()
                                .font_weight(FontWeight::SEMIBOLD)
                                .child("Annotation transfer"),
                        )
                        .children(transfer.iter().take(6).map(|feature| {
                            div().child(format!("{} · {}", feature.label, feature.location))
                        }))
                        .when(transfer.len() > 6, |pane| {
                            pane.child(format!("{} mapped annotations", transfer.len()))
                        })
                        .child(ui::action_button(
                            "accept-annotation-transfer",
                            "Add mapped annotations",
                            cx.listener(move |_, _, _, cx| {
                                cx.emit(ApplyTransfer(sequence.clone(), transfer.to_vec()))
                            }),
                            cx,
                        ))
                    },
                )
                .child(
                    div()
                        .id("comparison-rows")
                        .overflow_x_scroll()
                        .flex()
                        .flex_col()
                        .children(comparison.rows.iter().map(|row| {
                            let symbols =
                                String::from_utf8_lossy(&row.symbols[start..end]).into_owned();
                            alignment_row(row.name.clone(), &symbols, column - start, cx)
                        }))
                        .child(alignment_row(
                            "Consensus".into(),
                            &consensus,
                            column - start,
                            cx,
                        )),
                )
                .child(
                    div()
                        .font_weight(FontWeight::SEMIBOLD)
                        .child("Sequence logo at focus"),
                )
                .child(
                    div().flex().flex_col().gap(px(2.)).children(
                        column_logo(comparison, column)
                            .into_iter()
                            .map(|(symbol, bits)| {
                                div()
                                    .flex()
                                    .gap(px(8.))
                                    .items_center()
                                    .child(div().w(px(18.)).child(char::from(symbol).to_string()))
                                    .child(
                                        div().w(px(120.)).child(
                                            div()
                                                .h(px(7.))
                                                .w(relative((bits / 20.0_f64.log2()) as f32))
                                                .bg(cx.theme().primary),
                                        ),
                                    )
                                    .child(format!("{bits:.2} bits"))
                            }),
                    ),
                )
            })
    }
}

impl Drop for CompareView {
    fn drop(&mut self) {
        self.stop();
    }
}

impl Render for CompareView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let kinds = [
            (
                Operation::Alignment(ComparisonMethod::Global),
                "Global",
                self.selected.len() == 1,
            ),
            (
                Operation::Alignment(ComparisonMethod::Local),
                "Local",
                self.selected.len() == 1,
            ),
            (
                Operation::Alignment(ComparisonMethod::Multiple),
                "Multiple",
                self.selected.len() >= 2,
            ),
            (Operation::SelfDotPlot, "Self dot plot", true),
            (
                Operation::PairDotPlot,
                "Pair dot plot",
                self.selected.len() == 1,
            ),
        ];
        let candidates = if self.show_candidates {
            let count = self.candidates().count();
            let named: Arc<[(String, usize, bool)]> = self
                .candidates()
                .enumerate()
                .map(|(index, record)| {
                    (
                        record.name.clone(),
                        record.sequence.len(),
                        self.selected.contains(&index),
                    )
                })
                .collect();
            Some(
                div()
                    .flex()
                    .flex_col()
                    .gap(px(4.))
                    .when(count == 0, |pane| {
                        pane.child("Add another protein FASTA to compare sequences.")
                    })
                    .when(count > 0, |pane| {
                        let entity = cx.entity();
                        pane.child(
                            uniform_list("comparison-candidates", count, move |range, _, app| {
                                range
                                    .map(|index| {
                                        let (name, length, selected) = &named[index];
                                        let entity = entity.clone();
                                        div().h(px(29.)).child(ui::sidebar_row(
                                            ("candidate", index),
                                            format!("{name} · {length} aa"),
                                            *selected,
                                            move |_, _, app| {
                                                entity.update(app, |view, cx| {
                                                    view.toggle_candidate(index, cx)
                                                })
                                            },
                                            app,
                                        ))
                                    })
                                    .collect()
                            })
                            .h(px((count.min(6) * 29) as f32)),
                        )
                    }),
            )
        } else {
            None
        };
        div()
            .id("compare-view")
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .min_w_0()
            .overflow_y_scroll()
            .gap(px(8.))
            .py(px(8.))
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap(px(6.))
                    .items_center()
                    .child(ui::action_button(
                        "load-compare",
                        "Add protein FASTA…",
                        cx.listener(Self::load_candidates),
                        cx,
                    ))
                    .child(ui::action_button(
                        "toggle-comparison-candidates",
                        if self.show_candidates {
                            "Hide sequences"
                        } else {
                            "Show sequences"
                        },
                        cx.listener(|this, _, _, cx| {
                            this.show_candidates = !this.show_candidates;
                            cx.notify();
                        }),
                        cx,
                    )),
            )
            .when_some(candidates, |pane, candidates| pane.child(candidates))
            .child(
                div().flex().flex_wrap().gap(px(6.)).children(
                    kinds
                        .into_iter()
                        .filter(|(_, _, enabled)| *enabled)
                        .map(|(kind, name, _)| {
                            ui::action_button(
                                name,
                                name,
                                cx.listener(move |this, _, _, cx| this.run(kind, cx)),
                                cx,
                            )
                        }),
                ),
            )
            .when_some(self.status.clone(), |pane, message| {
                pane.child(
                    ui::status_bar(message, cx).when(self.cancel.is_some(), |bar| {
                        bar.child(ui::action_button(
                            "cancel-compare",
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
            .when_some(self.result.as_ref(), |pane, result| match result {
                Output::Alignment(comparison, transfer) => {
                    pane.child(self.alignment(comparison, transfer, cx))
                }
                Output::DotPlot(result) => pane.child(dot_plot_view(result.clone(), cx)),
                Output::Loaded(_) => pane,
            })
    }
}

fn alignment_row(name: String, sequence: &str, focus: usize, cx: &App) -> Div {
    div()
        .flex()
        .gap(px(8.))
        .border_b_1()
        .border_color(cx.theme().border)
        .child(div().w(px(110.)).flex_shrink_0().truncate().child(name))
        .child(
            div()
                .flex()
                .whitespace_nowrap()
                .font_family(cx.theme().mono_font_family.clone())
                .child(sequence[..focus].to_owned())
                .child(
                    div()
                        .bg(cx.theme().primary)
                        .text_color(cx.theme().primary_foreground)
                        .child(sequence[focus..=focus].to_owned()),
                )
                .child(sequence[focus + 1..].to_owned()),
        )
}

fn dot_plot_view(plot: Arc<DotPlot>, cx: &Context<CompareView>) -> Div {
    let accent = cx.theme().primary;
    let background = cx.theme().secondary;
    let dimensions = format!(
        "{} × {} aa · Exact {}-residue matches",
        plot.x_len, plot.y_len, plot.word_length
    );
    let starts = plot.x_len - plot.word_length + 1;
    let bins = plot.bins;
    let word = plot.word_length;
    let pick = cx.entity().downgrade();
    div().flex().flex_col().gap(px(8.)).child(dimensions).child(
        canvas(
            move |bounds, window, _| {
                window.on_mouse_event(move |event: &MouseDownEvent, phase, _, app| {
                    if !phase.bubble()
                        || event.button != MouseButton::Left
                        || !bounds.contains(&event.position)
                    {
                        return;
                    }
                    let relative = (event.position.x - bounds.left()) / bounds.size.width;
                    let column = ((relative * bins as f32) as usize).min(bins - 1);
                    let first = (column * starts).div_ceil(bins).min(starts - 1);
                    let end = ((column + 1) * starts).div_ceil(bins);
                    if first < end
                        && let Some(range) = ResidueRange::new(first, end + word - 1)
                    {
                        let _ = pick.update(app, |_, cx| cx.emit(ComparePick(range)));
                    }
                });
            },
            move |bounds, (), window, _| {
                window.paint_quad(fill(bounds, background));
                let width = bounds.size.width / plot.bins as f32;
                let height = bounds.size.height / plot.bins as f32;
                let maximum = plot.counts.iter().copied().max().unwrap_or(1).max(1) as f32;
                let maximum = maximum.ln_1p();
                for (index, &count) in plot
                    .counts
                    .iter()
                    .enumerate()
                    .filter(|(_, count)| **count != 0)
                {
                    let x = width * (index % plot.bins) as f32;
                    let y = height * (index / plot.bins) as f32;
                    let mark = Bounds::new(bounds.origin + point(x, y), size(width, height));
                    let alpha = 0.25 + 0.75 * (count as f32).ln_1p() / maximum;
                    window.paint_quad(fill(mark, accent.opacity(alpha)));
                }
            },
        )
        .w_full()
        .h(px(250.)),
    )
}

fn load_fasta(path: PathBuf, cancel: &AtomicBool) -> io::Result<Output> {
    let document = cargogene_import::import(&path, cargogene_import::Limits::default(), cancel)?;
    let records = read_proteins(&document, LoadMode::ExplicitFasta, cancel)?;
    if records.is_empty() {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Select a file with protein records.",
        ))
    } else {
        Ok(Output::Loaded(records))
    }
}
