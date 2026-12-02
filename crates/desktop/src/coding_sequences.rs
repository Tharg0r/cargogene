//! Select a local coding feature and inspect its source coordinates.

use crate::ui;
use cargogene_import::Document;
use cargogene_protein::{ResidueIndex, ResidueRange};
use cargogene_protein_workbench::{CdsProduct, Strand, Translation, read_coding_sequences};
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

pub(crate) struct OpenTranslatedProtein(pub Arc<Translation>);

pub(crate) struct CodingSequences {
    source: Arc<Document>,
    entries: Arc<[CodingEntry]>,
    shown: Arc<[usize]>,
    selected: Option<usize>,
    range: Option<ResidueRange>,
    cancel: Option<Arc<AtomicBool>>,
    status: Option<String>,
    range_error: Option<&'static str>,
    list_scroll: UniformListScrollHandle,
    filter: Entity<InputState>,
    residue: Entity<InputState>,
    _subscriptions: Vec<Subscription>,
}

struct CodingEntry {
    source_record: String,
    location: String,
    label: String,
    accession: Option<String>,
    search: String,
    translation: Result<Arc<Translation>, String>,
}

impl From<CdsProduct> for CodingEntry {
    fn from(product: CdsProduct) -> Self {
        let label = product
            .product
            .or_else(|| product.protein_id.clone())
            .unwrap_or_else(|| format!("CDS {}", product.feature_index + 1));
        let search = format!(
            "{label} {} {} {}",
            product.protein_id.as_deref().unwrap_or(""),
            product.source_record,
            product.location
        )
        .to_lowercase();
        Self {
            source_record: product.source_record,
            location: product.location,
            label,
            accession: product.protein_id,
            search,
            translation: product.result.map(Arc::new),
        }
    }
}

impl EventEmitter<OpenTranslatedProtein> for CodingSequences {}

impl Drop for CodingSequences {
    fn drop(&mut self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
    }
}

impl CodingSequences {
    pub(crate) fn new(source: Arc<Document>, window: &mut Window, cx: &mut Context<Self>) -> Self {
        let filter =
            cx.new(|cx| InputState::new(window, cx).placeholder("Filter coding sequences"));
        let residue = cx.new(|cx| InputState::new(window, cx).placeholder("Residue or range"));
        let subscriptions = vec![
            cx.subscribe(&filter, |this, _, event, cx| {
                if matches!(event, InputEvent::Change) {
                    this.apply_filter(cx);
                }
            }),
            cx.subscribe(&residue, |this, _, event, cx| {
                if matches!(event, InputEvent::PressEnter { .. }) {
                    this.go_to_range(cx);
                }
            }),
        ];
        let mut panel = Self {
            source,
            entries: Arc::from([]),
            shown: Arc::from([]),
            selected: None,
            range: None,
            cancel: None,
            status: None,
            range_error: None,
            list_scroll: UniformListScrollHandle::new(),
            filter,
            residue,
            _subscriptions: subscriptions,
        };
        panel.start(cx);
        panel
    }

    fn start(&mut self, cx: &mut Context<Self>) {
        if self.cancel.is_some() {
            return;
        }
        let pending = Arc::new(AtomicBool::new(false));
        let cancel = pending.clone();
        self.cancel = Some(pending.clone());
        self.status = Some("Translating coding sequences…".into());
        let source = self.source.clone();
        let task = cx.background_executor().spawn(async move {
            read_coding_sequences(&source, &cancel)
                .map(|products| {
                    products
                        .into_iter()
                        .map(CodingEntry::from)
                        .collect::<Arc<[_]>>()
                })
                .map_err(|error| error.to_string())
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if pending.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                this.status = None;
                match result {
                    Ok(entries) => {
                        this.entries = entries;
                        this.selected = this
                            .entries
                            .iter()
                            .position(|entry| entry.translation.is_ok());
                        this.apply_filter(cx);
                    }
                    Err(error) => this.status = Some(error),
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
        self.status = Some("The translation was canceled.".into());
        cx.notify();
    }

    fn apply_filter(&mut self, cx: &mut Context<Self>) {
        let query = self.filter.read(cx).value().trim().to_lowercase();
        self.shown = self
            .entries
            .iter()
            .enumerate()
            .filter(|(_, entry)| entry.search.contains(&query))
            .map(|(index, _)| index)
            .collect();
        if self
            .selected
            .is_none_or(|selected| !self.shown.contains(&selected))
        {
            self.selected = self.shown.first().copied();
            self.range = None;
            self.range_error = None;
            self.go_to_range(cx);
        }
        self.list_scroll.scroll_to_item(0, ScrollStrategy::Top);
        cx.notify();
    }

    fn select(&mut self, index: usize, window: &mut Window, cx: &mut Context<Self>) {
        if self.selected != Some(index) {
            self.selected = Some(index);
            self.range = None;
            self.range_error = None;
            self.residue
                .update(cx, |state, cx| state.set_value("", window, cx));
            cx.notify();
        }
    }

    fn selected_entry(&self) -> Option<&CodingEntry> {
        self.entries.get(self.selected?)
    }

    fn go_to_range(&mut self, cx: &mut Context<Self>) {
        let Some(length) = self
            .selected_entry()
            .and_then(|entry| entry.translation.as_ref().ok())
            .map(|translation| translation.record.sequence.len())
        else {
            return;
        };
        let text = self.residue.read(cx).value();
        let text = text.trim();
        let range = parse_range(text).filter(|range| range.end() <= length);
        self.range_error = (range.is_none() && !text.is_empty())
            .then_some("Enter a residue number or range within the protein.");
        if self.range_error.is_none() {
            self.range = range;
        }
        cx.notify();
    }

    fn open_protein(&mut self, cx: &mut Context<Self>) {
        if let Some(translation) = self
            .selected_entry()
            .and_then(|entry| entry.translation.as_ref().ok())
            .cloned()
        {
            cx.emit(OpenTranslatedProtein(translation));
        }
    }

    fn rows(&self, cx: &Context<Self>) -> impl IntoElement {
        let entity = cx.entity().downgrade();
        let entries = self.entries.clone();
        let shown = self.shown.clone();
        let selected = self.selected;
        uniform_list(
            "coding-sequence-results",
            shown.len(),
            move |range, _, app| {
                range
                    .map(|index| {
                        let index = shown[index];
                        let entry = &entries[index];
                        let entity = entity.clone();
                        let name = match &entry.translation {
                            Ok(translation) => format!(
                                "{} · {} aa",
                                entry.label,
                                translation.record.sequence.len()
                            ),
                            Err(_) => entry.label.clone(),
                        };
                        div().h(px(30.0)).child(ui::sidebar_row(
                            ("local-cds", index),
                            name,
                            selected == Some(index),
                            move |_, window, app| {
                                let _ =
                                    entity.update(app, |view, cx| view.select(index, window, cx));
                            },
                            app,
                        ))
                    })
                    .collect()
            },
        )
        .track_scroll(&self.list_scroll)
        .with_sizing_behavior(ListSizingBehavior::Auto)
        .w_full()
        .min_h_0()
        .flex_1()
    }

    fn inspect(&self, cx: &mut Context<Self>) -> AnyElement {
        let Some(entry) = self.selected_entry() else {
            return div().flex_1().into_any_element();
        };
        let title = entry.label.clone();
        let record = entry.source_record.clone();
        let location = entry.location.clone();
        let accession = entry.accession.clone();
        let result = entry
            .translation
            .as_ref()
            .map(Arc::clone)
            .map_err(Clone::clone);
        div()
            .id("inspect-local-cds")
            .flex()
            .flex_col()
            .flex_1()
            .min_w_0()
            .min_h_0()
            .gap(px(8.0))
            .overflow_y_scroll()
            .pl(px(12.0))
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .justify_between()
                    .items_center()
                    .gap(px(8.0))
                    .child(div().font_weight(FontWeight::SEMIBOLD).child(title))
                    .when(result.is_ok(), |pane| {
                        pane.child(ui::action_button(
                            "open-translated-protein",
                            "Open protein",
                            cx.listener(|this, _, _, cx| this.open_protein(cx)),
                            cx,
                        ))
                    }),
            )
            .child(
                div()
                    .text_color(cx.theme().muted_foreground)
                    .child(format!("{record} · {location}")),
            )
            .when_some(accession, |pane, accession| {
                pane.child(
                    div()
                        .text_color(cx.theme().muted_foreground)
                        .child(accession),
                )
            })
            .child(match result {
                Ok(translation) => {
                    let mapped = translation.codon_at(ResidueIndex::new(0)).is_some();
                    div()
                        .flex()
                        .flex_col()
                        .gap(px(7.0))
                        .when(mapped, |pane| {
                            pane.child(
                                div()
                                    .flex()
                                    .items_center()
                                    .gap(px(6.0))
                                    .child(div().w(px(144.0)).child(Input::new(&self.residue)))
                                    .child(ui::action_button(
                                        "cds-go-to",
                                        "Go",
                                        cx.listener(|this, _, _, cx| this.go_to_range(cx)),
                                        cx,
                                    )),
                            )
                        })
                        .when_some(self.range_error, |pane, error| {
                            pane.child(ui::status_bar(error, cx))
                        })
                        .child(coding_coordinates(&translation, self.range, cx))
                }
                Err(error) => ui::status_bar(error, cx),
            })
            .into_any_element()
    }
}

impl Render for CodingSequences {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let title = self
            .source
            .path
            .file_name()
            .unwrap_or_else(|| self.source.path.as_os_str())
            .to_string_lossy()
            .into_owned();
        let count = self.entries.len();
        let shown = self.shown.len();
        let metadata = if count == shown {
            format!("{count} coding sequences")
        } else {
            format!("{shown} of {count} coding sequences")
        };
        let pane = div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .min_w_0()
            .gap(px(8.0))
            .when_some(self.status.clone(), |pane, status| {
                pane.child(
                    ui::status_bar(status, cx)
                        .when(self.cancel.is_some(), |bar| {
                            bar.child(ui::action_button(
                                "cancel-local-cds",
                                "Cancel",
                                cx.listener(|this, _, _, cx| this.cancel(cx)),
                                cx,
                            ))
                        })
                        .when(self.cancel.is_none() && count == 0, |bar| {
                            bar.child(ui::action_button(
                                "retry-local-cds",
                                "Retry",
                                cx.listener(|this, _, _, cx| this.start(cx)),
                                cx,
                            ))
                        }),
                )
            })
            .when(count == 0 && self.status.is_none(), |pane| {
                pane.child("The file contains no coding sequences.")
            })
            .when(count > 0, |pane| {
                pane.child(
                    div()
                        .flex()
                        .flex_1()
                        .min_w_0()
                        .min_h_0()
                        .child(
                            div()
                                .flex()
                                .flex_col()
                                .gap(px(6.0))
                                .w(relative(0.37))
                                .max_w(px(310.0))
                                .min_w(px(160.0))
                                .flex_shrink_0()
                                .pr(px(10.0))
                                .border_r_1()
                                .border_color(cx.theme().border)
                                .child(Input::new(&self.filter))
                                .when(shown == 0, |list| {
                                    list.child("No coding sequences match the filter.")
                                })
                                .when(shown > 0, |list| list.child(self.rows(cx))),
                        )
                        .child(self.inspect(cx)),
                )
            });
        ui::document_pane(title, metadata, pane, cx)
    }
}

pub(crate) fn coding_coordinates(
    translation: &Translation,
    range: Option<ResidueRange>,
    cx: &App,
) -> Div {
    const ROW_LIMIT: usize = 12;
    let summary = format!(
        "Genetic code {} · Codon start {} · {}",
        translation.genetic_code, translation.codon_start, translation.genetic_code_release
    );
    let pane = div()
        .flex()
        .flex_col()
        .gap(px(5.0))
        .child(div().text_color(cx.theme().muted_foreground).child(summary))
        .children(
            translation
                .warnings
                .iter()
                .map(|message| ui::status_bar(message.clone(), cx)),
        );
    if translation.codon_at(ResidueIndex::new(0)).is_none() {
        return pane.child("No verified residue-to-codon map is available.");
    }
    let length = translation.record.sequence.len();
    let range = range
        .and_then(|selected| selected.intersection(ResidueRange::new(0, length)?))
        .map_or_else(|| 0..length.min(ROW_LIMIT), ResidueRange::offsets);
    let mut rows = pane.child(codon_row(
        "Residue",
        "Amino acid",
        "CDS",
        "Source bases",
        true,
        cx,
    ));
    for index in range.clone().take(ROW_LIMIT) {
        let Some(codon) = translation.codon_at(ResidueIndex::new(index)) else {
            continue;
        };
        let length = codon.source.iter().flatten().count();
        let bases =
            String::from_utf8_lossy(&translation.coding[codon.offset..codon.offset + length])
                .into_owned();
        let source = codon
            .source
            .iter()
            .flatten()
            .map(|base| {
                let strand = match base.strand {
                    Strand::Forward => '+',
                    Strand::Reverse => '−',
                };
                format!("{}{strand}", base.position + 1)
            })
            .collect::<Vec<_>>()
            .join(", ");
        rows = rows.child(codon_row(
            (index + 1).to_string(),
            char::from(codon.amino_acid).to_string(),
            bases,
            source,
            false,
            cx,
        ));
    }
    rows.when(range.len() > ROW_LIMIT, |pane| {
        pane.child(div().text_color(cx.theme().muted_foreground).child(format!(
            "Showing {} of {} selected residues",
            ROW_LIMIT,
            range.len()
        )))
    })
}

fn codon_row(
    residue: impl Into<SharedString>,
    amino_acid: impl Into<SharedString>,
    cds: impl Into<SharedString>,
    source: impl Into<SharedString>,
    heading: bool,
    cx: &App,
) -> Div {
    div()
        .flex()
        .gap(px(5.0))
        .items_center()
        .min_h(px(24.0))
        .border_b_1()
        .border_color(cx.theme().border)
        .when(heading, |row| row.text_color(cx.theme().muted_foreground))
        .child(div().w(px(54.0)).child(residue.into()))
        .child(div().w(px(82.0)).child(amino_acid.into()))
        .child(div().w(px(36.0)).child(cds.into()))
        .child(div().flex_1().min_w_0().child(source.into()))
}

fn parse_range(value: &str) -> Option<ResidueRange> {
    if let Some((start, end)) = value.split_once(['-', '–']) {
        ResidueRange::from_one_based(start.trim().parse().ok()?, end.trim().parse().ok()?)
    } else {
        ResidueRange::single(ResidueIndex::from_one_based(value.parse().ok()?)?)
    }
}
