mod editor;
mod features;
mod sequence;

use std::mem;

use editor::{EditTarget, Editor};

use cargogene_protein::{
    ProteinFeature, ProteinRecord, ProteinSearch, ProteinSequence, ResidueIndex, ResidueRange,
    SearchMode,
};
use gpui::prelude::FluentBuilder;
use gpui::{
    App, AppContext, ClipboardItem, Context, Div, Entity, EventEmitter, FocusHandle,
    InteractiveElement, IntoElement, KeyDownEvent, MouseButton, ParentElement, Render, Styled,
    Subscription, UniformListScrollHandle, Window,
    component::{
        ActiveTheme, Selectable, Sizable,
        button::{Button, ButtonVariants},
        input::{InputEvent, InputState},
    },
    div, px,
};

const SEARCH_LIMIT: usize = 10_000;
const HISTORY_LIMIT: usize = 24;

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum ProteinPane {
    #[default]
    Sequence,
    Features,
}

pub(crate) enum ProteinViewerEvent {
    SelectionChanged,
    RecordChanged,
    Extracted(Box<ProteinRecord>),
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
enum ResidueColor {
    #[default]
    Plain,
    Polarity,
    Charge,
    Hydropathy,
}

struct ProteinHistory {
    previous: Vec<ProteinRecord>,
    next: Vec<ProteinRecord>,
}

pub(crate) struct ProteinViewer {
    records: Vec<ProteinRecord>,
    history: Vec<ProteinHistory>,
    record: usize,
    pane: ProteinPane,
    selection: Option<ResidueRange>,
    anchor: Option<ResidueIndex>,
    focus_residue: Option<ResidueIndex>,
    dragging: bool,
    focus: FocusHandle,
    sequence_scroll: UniformListScrollHandle,
    rows: usize,
    columns: usize,
    linear_start: usize,
    jump: Option<ResidueIndex>,
    show_find: bool,
    show_display: bool,
    show_tracks: bool,
    show_record_list: bool,
    wrap: bool,
    three_letters: bool,
    residue_color: ResidueColor,
    find: Entity<InputState>,
    go_to: Entity<InputState>,
    find_mode: SearchMode,
    find_version: usize,
    matches: Vec<ResidueRange>,
    match_index: usize,
    find_note: Option<String>,
    filter: Entity<InputState>,
    feature_sort: features::Sort,
    feature_index: Option<usize>,
    tracks: features::Tracks,
    editor: Editor,
    _subscriptions: Vec<Subscription>,
}

impl EventEmitter<ProteinViewerEvent> for ProteinViewer {}

impl ProteinViewer {
    pub(crate) fn new(
        records: Vec<ProteinRecord>,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        let find = cx.new(|cx| InputState::new(window, cx).placeholder("Find residues"));
        let go_to = cx.new(|cx| InputState::new(window, cx).placeholder("Residue #"));
        let filter = cx.new(|cx| {
            InputState::new(window, cx).placeholder("Filter by name, type, source, or evidence")
        });
        let editor = Editor::new(window, cx);
        let mut subscriptions = vec![
            cx.subscribe(&find, |this, _, event, cx| match event {
                InputEvent::PressEnter { shift, .. } => {
                    if this.matches.is_empty() {
                        this.start_find(cx);
                    } else {
                        this.next_match(*shift, cx);
                    }
                }
                InputEvent::Change => {
                    this.clear_find();
                    cx.notify();
                }
                _ => {}
            }),
            cx.subscribe(&go_to, |this, _, event, cx| {
                if matches!(event, InputEvent::PressEnter { .. }) {
                    this.go_to_position(cx);
                }
            }),
            cx.subscribe(&filter, |_, _, event, cx| {
                if matches!(event, InputEvent::Change) {
                    cx.notify();
                }
            }),
        ];
        subscriptions.extend(editor.subscribe(cx));

        let history = records
            .iter()
            .map(|_| ProteinHistory {
                previous: Vec::new(),
                next: Vec::new(),
            })
            .collect();
        Self {
            records,
            history,
            record: 0,
            pane: ProteinPane::default(),
            selection: None,
            anchor: None,
            focus_residue: None,
            dragging: false,
            focus: cx.focus_handle(),
            sequence_scroll: UniformListScrollHandle::new(),
            rows: 1,
            columns: 40,
            linear_start: 0,
            jump: None,
            show_find: false,
            show_display: false,
            show_tracks: false,
            show_record_list: false,
            wrap: true,
            three_letters: false,
            residue_color: ResidueColor::Plain,
            find,
            go_to,
            find_mode: SearchMode::Exact,
            find_version: 0,
            matches: Vec::new(),
            match_index: 0,
            find_note: None,
            filter,
            feature_sort: features::Sort::default(),
            feature_index: None,
            tracks: features::Tracks::default(),
            editor,
            _subscriptions: subscriptions,
        }
    }

    pub(crate) fn active_record(&self) -> Option<&ProteinRecord> {
        self.records.get(self.record)
    }

    pub(crate) fn records(&self) -> &[ProteinRecord] {
        &self.records
    }

    pub(crate) fn active_index(&self) -> usize {
        self.record
    }

    pub(crate) fn selection(&self) -> Option<ResidueRange> {
        self.selection
    }

    pub(crate) fn set_pane(&mut self, pane: ProteinPane, cx: &mut Context<Self>) {
        if self.pane != pane {
            self.pane = pane;
            cx.notify();
        }
    }

    pub(crate) fn select(&mut self, selection: Option<ResidueRange>, cx: &mut Context<Self>) {
        let length = self
            .active_record()
            .map_or(0, |record| record.sequence.len());
        let selection = selection.filter(|range| range.end() <= length);
        self.anchor = selection.map(ResidueRange::start);
        self.focus_residue = selection.map(|range| ResidueIndex::new(range.end() - 1));
        self.jump = self.anchor;
        self.set_selection(selection, cx);
        cx.notify();
    }

    pub(crate) fn apply_features(
        &mut self,
        reference: &ProteinSequence,
        features: Vec<ProteinFeature>,
        cx: &mut Context<Self>,
    ) -> bool {
        let Some(mut updated) = self.active_record().cloned() else {
            return false;
        };
        if !reference
            .symbols()
            .eq_ignore_ascii_case(updated.sequence.symbols())
        {
            return false;
        }
        if updated.add_features(features) > 0 {
            self.replace_record(updated, cx);
        }
        true
    }

    fn set_selection(&mut self, selection: Option<ResidueRange>, cx: &mut Context<Self>) {
        if self.selection != selection {
            self.selection = selection;
            cx.emit(ProteinViewerEvent::SelectionChanged);
            cx.notify();
        }
    }

    fn choose_record(&mut self, record: usize, cx: &mut Context<Self>) {
        self.show_record_list = false;
        if self.record != record && record < self.records.len() {
            self.record = record;
            self.linear_start = 0;
            self.jump = Some(ResidueIndex::new(0));
            self.anchor = None;
            self.focus_residue = None;
            self.feature_index = None;
            self.editor.close();
            self.tracks = features::Tracks::default();
            self.clear_find();
            self.sequence_scroll = UniformListScrollHandle::new();
            self.set_selection(None, cx);
            cx.emit(ProteinViewerEvent::RecordChanged);
        }
        cx.notify();
    }

    fn set_residue(&mut self, residue: ResidueIndex, extend: bool, cx: &mut Context<Self>) {
        if !extend || self.anchor.is_none() {
            self.anchor = Some(residue);
        }
        self.focus_residue = Some(residue);
        let anchor = self.anchor.unwrap_or(residue);
        let low = residue.min(anchor).offset();
        let high = residue.max(anchor).offset();
        self.feature_index = None;
        self.set_selection(ResidueRange::new(low, high + 1), cx);
    }

    fn clear_find(&mut self) {
        self.find_version = self.find_version.wrapping_add(1);
        self.matches.clear();
        self.match_index = 0;
        self.find_note = None;
    }

    fn start_find(&mut self, cx: &mut Context<Self>) {
        self.clear_find();
        let query = self.find.read(cx).value();
        if query.trim().is_empty() {
            cx.notify();
            return;
        }
        if query.len() > 2_048 {
            self.find_note = Some("Enter a query of up to 2,048 characters.".into());
            cx.notify();
            return;
        }
        let Some(sequence) = self.active_record().map(|record| record.sequence.clone()) else {
            return;
        };
        let request = self.find_version;
        let mode = self.find_mode;
        self.find_note = Some("Searching…".into());
        cx.notify();
        let task = cx.background_executor().spawn(async move {
            let search = ProteinSearch::new(query.trim(), mode).map_err(|_| ())?;
            Ok::<_, ()>(
                search
                    .find(&sequence)
                    .take(SEARCH_LIMIT + 1)
                    .collect::<Vec<_>>(),
            )
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if request != this.find_version {
                    return;
                }
                match result {
                    Ok(mut matches) => {
                        let more = matches.len() > SEARCH_LIMIT;
                        matches.truncate(SEARCH_LIMIT);
                        let count = matches.len();
                        this.find_note = Some(if count == 0 {
                            "No matches".into()
                        } else if more {
                            format!("{SEARCH_LIMIT}+ matches")
                        } else {
                            format!("{count} {}", if count == 1 { "match" } else { "matches" })
                        });
                        this.matches = matches;
                        if let Some(first) = this.matches.first().copied() {
                            this.select(Some(first), cx);
                        }
                    }
                    Err(_) => this.find_note = Some("The search pattern is invalid.".into()),
                }
                cx.notify();
            });
        })
        .detach();
    }

    fn next_match(&mut self, backwards: bool, cx: &mut Context<Self>) {
        let len = self.matches.len();
        if len > 0 {
            self.match_index = if backwards {
                (self.match_index + len - 1) % len
            } else {
                (self.match_index + 1) % len
            };
            self.select(Some(self.matches[self.match_index]), cx);
        }
    }

    fn go_to_position(&mut self, cx: &mut Context<Self>) {
        let position = self.go_to.read(cx).value();
        let length = self
            .active_record()
            .map_or(0, |record| record.sequence.len());
        let parsed = position.trim().parse::<usize>().ok();
        if let Some(index) = parsed.and_then(ResidueIndex::from_one_based)
            && index.offset() < length
        {
            self.find_note = None;
            self.select(ResidueRange::single(index), cx);
        } else {
            self.find_note = Some(format!("Enter a residue number from 1 to {length}."));
            cx.notify();
        }
    }

    fn copy_selection(&self, cx: &mut App) {
        if let Some(symbols) = self
            .selection
            .and_then(|range| self.active_record()?.sequence.slice(range))
        {
            cx.write_to_clipboard(ClipboardItem::new_string(
                String::from_utf8_lossy(symbols).into_owned(),
            ));
        }
    }

    fn extract_selection(&self, cx: &mut Context<Self>) {
        let Some(record) = self.active_record() else {
            return;
        };
        let Some(range) = self.selection else {
            return;
        };
        if let Some(fragment) = record.extract(range) {
            cx.emit(ProteinViewerEvent::Extracted(Box::new(fragment)));
        }
    }

    fn fragment_provenance(&self, cx: &Context<Self>) -> Div {
        let Some(provenance) = self
            .active_record()
            .and_then(|record| record.fragment.as_ref())
        else {
            return div();
        };
        let source = if let Some(source) = &provenance.original_source {
            format!("Original source {} {}", source.database, source.accession)
        } else if let Some(accession) = &provenance.original_accession {
            format!("Original accession {accession}")
        } else {
            format!("Extracted from {}", provenance.parent_name)
        };
        let omitted = provenance.omitted;
        div()
            .flex()
            .flex_col()
            .flex_shrink_0()
            .gap(px(2.))
            .text_xs()
            .text_color(cx.theme().muted_foreground)
            .child(source)
            .when(omitted.total() != 0, |this| {
                let reasons = [
                    (omitted.outside, "outside the selection"),
                    (omitted.partial, "partly selected"),
                    (omitted.unmapped, "unmapped"),
                    (omitted.stale, "stale"),
                ]
                .into_iter()
                .filter(|(count, _)| *count != 0)
                .map(|(count, reason)| format!("{count} {reason}"))
                .collect::<Vec<_>>()
                .join(" · ");
                this.child(format!("Omitted features · {reasons}"))
            })
    }

    fn handle_key(&mut self, event: &KeyDownEvent, window: &mut Window, cx: &mut Context<Self>) {
        if !self.focus.is_focused(window) {
            return;
        }
        let modifiers = event.keystroke.modifiers;
        let command = modifiers.platform || modifiers.control;
        let key = event.keystroke.key.as_str();
        if command && key == "f" {
            self.show_find = true;
            self.find.update(cx, |input, cx| input.focus(window, cx));
            cx.notify();
        } else if command && key == "c" {
            self.copy_selection(cx);
        } else if command && key == "z" {
            self.restore_record(modifiers.shift, cx);
        } else if key == "escape" {
            self.feature_index = None;
            self.select(None, cx);
        } else if matches!(key, "left" | "right" | "up" | "down" | "home" | "end") {
            let length = self
                .active_record()
                .map_or(0, |record| record.sequence.len());
            if length == 0 {
                return;
            }
            let current = self.focus_residue.map_or(0, ResidueIndex::offset);
            let target = match key {
                "left" => current.saturating_sub(1),
                "right" => current + 1,
                "up" => current.saturating_sub(self.columns),
                "down" => current + self.columns,
                "home" => 0,
                "end" => length - 1,
                _ => current,
            }
            .min(length - 1);
            let residue = ResidueIndex::new(target);
            self.set_residue(residue, modifiers.shift, cx);
            self.jump = Some(residue);
            cx.notify();
        } else {
            return;
        }
        cx.stop_propagation();
    }

    fn replace_record(&mut self, updated: ProteinRecord, cx: &mut Context<Self>) {
        let history = &mut self.history[self.record];
        history
            .previous
            .push(mem::replace(&mut self.records[self.record], updated));
        if history.previous.len() > HISTORY_LIMIT {
            history.previous.remove(0);
        }
        history.next.clear();
        self.after_edit(cx);
    }

    fn restore_record(&mut self, redo: bool, cx: &mut Context<Self>) {
        let Some(history) = self.history.get_mut(self.record) else {
            return;
        };
        let (from, to) = if redo {
            (&mut history.next, &mut history.previous)
        } else {
            (&mut history.previous, &mut history.next)
        };
        if let Some(updated) = from.pop() {
            to.push(mem::replace(&mut self.records[self.record], updated));
            self.feature_index = None;
            self.select(self.selection, cx);
            self.after_edit(cx);
        }
    }

    fn after_edit(&mut self, cx: &mut Context<Self>) {
        self.clear_find();
        self.editor.close();
        cx.emit(ProteinViewerEvent::RecordChanged);
        cx.notify();
    }

    fn render_records(&self, cx: &Context<Self>) -> impl IntoElement {
        let count = self.records.len();
        if count <= 1 {
            return div();
        }
        let title = format!("Record {} of {count}  ▾", self.record + 1);
        div()
            .flex()
            .flex_col()
            .items_start()
            .min_w_0()
            .child(self.button(
                "protein-records",
                title,
                cx.listener(|this, _, _, cx| {
                    this.show_record_list = !this.show_record_list;
                    cx.notify();
                }),
            ))
            .when(self.show_record_list, |this| {
                let entity = cx.entity().downgrade();
                this.child(
                    div()
                        .flex()
                        .flex_col()
                        .w_full()
                        .h(px((count.min(5) * 28) as f32))
                        .border_b_1()
                        .border_color(cx.theme().border)
                        .child(
                            gpui::uniform_list(
                                "protein-record-list",
                                self.records.len(),
                                move |range, _, app| {
                                    let Some(entity) = entity.upgrade() else {
                                        return Vec::new();
                                    };
                                    let viewer = entity.read(app);
                                    range
                                        .map(|index| {
                                            let record = &viewer.records[index];
                                            let entity = entity.downgrade();
                                            let title =
                                                if let Some(description) = &record.description {
                                                    format!(
                                                        "{} · {description} · {} aa",
                                                        record.name,
                                                        record.sequence.len()
                                                    )
                                                } else {
                                                    format!(
                                                        "{} · {} aa",
                                                        record.name,
                                                        record.sequence.len()
                                                    )
                                                };
                                            Button::new(("protein-record", index))
                                                .ghost()
                                                .selected(index == viewer.record)
                                                .accessibility_label(title.clone())
                                                .w_full()
                                                .h(px(28.))
                                                .child(div().w_full().truncate().child(title))
                                                .on_click(move |_, _, cx| {
                                                    let _ = entity.update(cx, |this, cx| {
                                                        this.choose_record(index, cx)
                                                    });
                                                })
                                        })
                                        .collect()
                                },
                            )
                            .w_full()
                            .flex_1(),
                        ),
                )
            })
    }

    fn button(
        &self,
        id: impl Into<gpui::ElementId>,
        title: impl Into<gpui::SharedString>,
        action: impl Fn(&gpui::ClickEvent, &mut Window, &mut App) + 'static,
    ) -> Button {
        let title = title.into();
        Button::new(id)
            .ghost()
            .small()
            .accessibility_label(title.clone())
            .child(title)
            .on_click(action)
    }

    fn footer(&self, cx: &Context<Self>) -> Div {
        let Some(selection) = self.selection else {
            return div();
        };
        div()
            .flex()
            .flex_wrap()
            .items_center()
            .gap(px(4.))
            .pt(px(6.))
            .border_t_1()
            .border_color(cx.theme().border)
            .child(
                div()
                    .flex_1()
                    .min_w_0()
                    .child(format!("Selected {selection} · {} aa", selection.len())),
            )
            .child(self.button(
                "protein-copy",
                "Copy",
                cx.listener(|this, _, _, cx| this.copy_selection(cx)),
            ))
            .child(self.button(
                "protein-copy-position",
                "Copy range",
                cx.listener(|this, _, _, cx| {
                    if let Some(range) = this.selection {
                        cx.write_to_clipboard(ClipboardItem::new_string(range.to_string()));
                    }
                }),
            ))
            .child(self.button(
                "protein-extract",
                "Extract",
                cx.listener(|this, _, _, cx| this.extract_selection(cx)),
            ))
            .child(self.button(
                "protein-annotate",
                "Annotate",
                cx.listener(move |this, _, window, cx| {
                    this.begin_edit(EditTarget::Create(selection), window, cx);
                }),
            ))
    }
}

impl Render for ProteinViewer {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .id("protein-viewer")
            .track_focus(&self.focus)
            .on_key_down(cx.listener(Self::handle_key))
            .on_mouse_up(
                MouseButton::Left,
                cx.listener(|this, _, _, _| this.dragging = false),
            )
            .on_mouse_up_out(
                MouseButton::Left,
                cx.listener(|this, _, _, _| this.dragging = false),
            )
            .flex()
            .flex_col()
            .flex_1()
            .min_w_0()
            .min_h_0()
            .gap(px(6.))
            .child(self.render_records(cx))
            .child(self.fragment_provenance(cx))
            .child(match self.pane {
                ProteinPane::Sequence => self.sequence_pane(window, cx),
                ProteinPane::Features => self.features_pane(cx),
            })
            .child(self.feature_inspector(cx))
            .child(self.edit_form(cx))
            .child(self.footer(cx))
    }
}
