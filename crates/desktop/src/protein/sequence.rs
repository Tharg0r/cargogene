use std::{cell::Cell, rc::Rc};

use cargogene_protein::{ProteinSequence, ResidueIndex, ResidueRange, SearchMode, properties};
use gpui::{
    App, Bounds, Context, Div, HighlightStyle, Hsla, InteractiveElement, MouseButton,
    ParentElement, Pixels, Point, ScrollStrategy, Styled, StyledText, Window, canvas,
    component::{ActiveTheme, Selectable, Sizable, input::Input},
    div, fill, font, point,
    prelude::FluentBuilder,
    px, size, uniform_list,
};

use super::{Editor, ProteinViewer, ResidueColor};

const ROW: Pixels = px(29.);
const LABEL: Pixels = px(60.);
const TEXT_SIZE: Pixels = px(13.);
const GROUP: usize = 10;
const MAX_COLUMNS: usize = 120;

impl ProteinViewer {
    pub(super) fn sequence_pane(&mut self, window: &mut Window, cx: &Context<Self>) -> Div {
        let Some(record) = self.active_record() else {
            return div().child("No protein records");
        };
        let sequence = record.sequence.clone();
        let symbol_count = sequence.symbols().len();
        let mono = cx.theme().mono_font_family.clone();
        let text_font = window.text_system().resolve_font(&font(mono.clone()));
        let char_size = window
            .text_system()
            .advance(text_font, TEXT_SIZE, 'M')
            .map_or(px(8.), |advance| advance.width);
        let width = (window.viewport_size().width - px(256.) - LABEL * 2.).max(px(20.));
        let letters = if self.three_letters { 4 } else { 1 };
        let approximate_columns = (width / char_size.max(px(1.))) as usize;
        let block = letters * GROUP + 1;
        let columns = ((approximate_columns / block) * GROUP).clamp(GROUP, MAX_COLUMNS);
        let prior_columns = std::mem::replace(&mut self.columns, columns);
        self.rows = symbol_count.div_ceil(columns).max(1);
        let scroll = self.sequence_scroll.clone();
        if let Some(position) = self
            .jump
            .take()
            .and_then(|residue| sequence.symbol_offset(residue))
        {
            if self.wrap {
                scroll.scroll_to_item(position / columns, ScrollStrategy::Center);
            } else {
                self.linear_start = (position / columns) * columns;
            }
        } else if self.wrap && prior_columns != columns {
            let handle = scroll.0.borrow();
            let offset = (-handle.base_handle.offset().y / ROW).max(0.0) as usize;
            drop(handle);
            let start = (offset * prior_columns) / columns;
            scroll.scroll_to_item(start, ScrollStrategy::Top);
        }

        let title = if self.wrap { "Wrapped" } else { "Linear" };
        let history = self.history.get(self.record);
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .gap(px(5.))
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .items_center()
                    .gap(px(4.))
                    .child(
                        self.button(
                            "protein-show-find",
                            "Find",
                            cx.listener(|this, _, window, cx| {
                                this.show_find = !this.show_find;
                                if this.show_find {
                                    this.find.update(cx, |input, cx| input.focus(window, cx));
                                }
                                cx.notify();
                            }),
                        )
                        .selected(self.show_find),
                    )
                    .when(
                        self.active_record()
                            .is_some_and(|record| !record.features.is_empty()),
                        |this| {
                            this.child(
                                self.button(
                                    "protein-show-tracks",
                                    "Tracks",
                                    cx.listener(|this, _, _, cx| {
                                        this.show_tracks = !this.show_tracks;
                                        cx.notify();
                                    }),
                                )
                                .selected(self.show_tracks),
                            )
                        },
                    )
                    .child(
                        self.button(
                            "protein-show-display",
                            "Display",
                            cx.listener(|this, _, _, cx| {
                                this.show_display = !this.show_display;
                                cx.notify();
                            }),
                        )
                        .selected(self.show_display),
                    )
                    .when(self.selection.is_some(), |this| {
                        this.child(self.button(
                            "protein-edit-selection",
                            "Replace…",
                            cx.listener(|this, _, window, cx| {
                                this.begin_edit(Editor::Sequence, window, cx);
                            }),
                        ))
                    })
                    .when(
                        history.is_some_and(|history| !history.previous.is_empty()),
                        |this| {
                            this.child(self.button(
                                "protein-undo",
                                "Undo",
                                cx.listener(|this, _, _, cx| this.restore_record(false, cx)),
                            ))
                        },
                    )
                    .when(
                        history.is_some_and(|history| !history.next.is_empty()),
                        |this| {
                            this.child(self.button(
                                "protein-redo",
                                "Redo",
                                cx.listener(|this, _, _, cx| this.restore_record(true, cx)),
                            ))
                        },
                    ),
            )
            .when(self.show_find, |outer| outer.child(self.search_bar(cx)))
            .when(self.show_display, |outer| {
                outer.child(
                    div()
                        .flex()
                        .flex_wrap()
                        .gap(px(4.))
                        .items_center()
                        .p(px(4.))
                        .bg(cx.theme().muted)
                        .child(self.button(
                            "protein-wrap",
                            title,
                            cx.listener(|this, _, _, cx| {
                                this.wrap = !this.wrap;
                                this.jump = this.focus_residue;
                                cx.notify();
                            }),
                        ))
                        .child(self.button(
                            "protein-three-letter",
                            if self.three_letters {
                                "3-letter codes"
                            } else {
                                "1-letter codes"
                            },
                            cx.listener(|this, _, _, cx| {
                                this.three_letters = !this.three_letters;
                                cx.notify();
                            }),
                        ))
                        .child(
                            div()
                                .pl(px(4.))
                                .text_color(cx.theme().muted_foreground)
                                .child("Color"),
                        )
                        .children(
                            [
                                ("None", ResidueColor::Plain),
                                ("Polarity", ResidueColor::Polarity),
                                ("Charge", ResidueColor::Charge),
                                ("Hydropathy", ResidueColor::Hydropathy),
                            ]
                            .into_iter()
                            .enumerate()
                            .map(|(index, (label, color))| {
                                self.button(
                                    ("protein-color", index),
                                    label,
                                    cx.listener(move |this, _, _, cx| {
                                        this.residue_color = color;
                                        cx.notify();
                                    }),
                                )
                                .selected(self.residue_color == color)
                            }),
                        ),
                )
            })
            .child(self.overview(sequence.clone(), cx))
            .child(self.track_lanes(cx))
            .when(symbol_count == 0, |this| {
                this.child(div().py(px(8.)).child("This record has no symbols."))
            })
            .when(symbol_count != 0 && self.wrap, |this| {
                let entity = cx.entity().downgrade();
                this.child(
                    uniform_list("protein-sequence", self.rows, move |range, _, app| {
                        let Some(entity) = entity.upgrade() else {
                            return Vec::new();
                        };
                        let viewer = entity.read(app);
                        range
                            .map(|index| {
                                let start = index * columns;
                                sequence_row(
                                    &sequence,
                                    start,
                                    columns,
                                    mono.clone(),
                                    viewer,
                                    entity.clone(),
                                    app,
                                )
                            })
                            .collect()
                    })
                    .track_scroll(&scroll)
                    .w_full()
                    .flex_1()
                    .min_h_0(),
                )
            })
            .when(symbol_count != 0 && !self.wrap, |this| {
                let sequence = &self.active_record().unwrap().sequence;
                let start = self.linear_start.min(symbol_count - 1);
                this.child(sequence_row(
                    sequence,
                    start,
                    columns,
                    cx.theme().mono_font_family.clone(),
                    self,
                    cx.entity(),
                    cx,
                ))
                .child(
                    div()
                        .flex()
                        .items_center()
                        .gap(px(6.))
                        .when(start > 0, |this| {
                            this.child(self.button(
                                "protein-line-prev",
                                "Previous",
                                cx.listener(|this, _, _, cx| {
                                    this.linear_start =
                                        this.linear_start.saturating_sub(this.columns);
                                    cx.notify();
                                }),
                            ))
                        })
                        .when(start + columns < symbol_count, |this| {
                            this.child(self.button(
                                "protein-line-next",
                                "Next",
                                cx.listener(|this, _, _, cx| {
                                    this.linear_start += this.columns;
                                    cx.notify();
                                }),
                            ))
                        }),
                )
            })
    }

    fn search_bar(&self, cx: &Context<Self>) -> Div {
        let mode = self.find_mode;
        div()
            .flex()
            .flex_wrap()
            .items_center()
            .gap(px(5.))
            .p(px(4.))
            .bg(cx.theme().muted)
            .child(
                div()
                    .w(px(144.))
                    .child(Input::new(&self.find).small().cleanable(true)),
            )
            .child(self.button(
                "protein-find-mode",
                if mode == SearchMode::Exact {
                    "Exact"
                } else {
                    "Regular expression"
                },
                cx.listener(move |this, _, _, cx| {
                    this.find_mode = if mode == SearchMode::Exact {
                        SearchMode::Pattern
                    } else {
                        SearchMode::Exact
                    };
                    this.clear_find();
                    cx.notify();
                }),
            ))
            .child(self.button(
                "protein-find-submit",
                "Find",
                cx.listener(|this, _, _, cx| this.start_find(cx)),
            ))
            .when(!self.matches.is_empty(), |this| {
                this.child(self.button(
                    "protein-find-prev",
                    "Previous match",
                    cx.listener(|this, _, _, cx| this.next_match(true, cx)),
                ))
                .child(self.button(
                    "protein-find-next",
                    "Next match",
                    cx.listener(|this, _, _, cx| this.next_match(false, cx)),
                ))
            })
            .child(div().w(px(110.)).child(Input::new(&self.go_to).small()))
            .child(self.button(
                "protein-go-to",
                "Go",
                cx.listener(|this, _, _, cx| this.go_to_position(cx)),
            ))
            .children(self.find_note.clone())
    }

    fn overview(&self, sequence: ProteinSequence, cx: &Context<Self>) -> Div {
        let length = sequence.len();
        if length == 0 {
            return div();
        }
        let scroll = self.sequence_scroll.clone();
        let columns = self.columns;
        let linear_start = self.linear_start;
        let wrap = self.wrap;
        let selection = self.selection;
        let state = Rc::new(Cell::new(Bounds::default()));
        let target = state.clone();
        let line = cx.theme().border;
        let accent = cx.theme().primary;
        let viewport = cx.theme().secondary;
        div()
            .flex()
            .items_center()
            .gap(px(8.))
            .h(px(28.))
            .child(
                div()
                    .text_xs()
                    .text_color(cx.theme().muted_foreground)
                    .child("1"),
            )
            .child(
                div()
                    .flex_1()
                    .min_w_0()
                    .h_full()
                    .cursor_pointer()
                    .on_mouse_down(
                        MouseButton::Left,
                        cx.listener(move |this, event: &gpui::MouseDownEvent, _, cx| {
                            let bounds = target.get();
                            if bounds.size.width > px(0.) {
                                let fraction = ((event.position.x - bounds.origin.x)
                                    / bounds.size.width)
                                    .clamp(0.0, 1.0);
                                let offset =
                                    ((length as f64 * fraction as f64) as usize).min(length - 1);
                                this.select(ResidueRange::single(ResidueIndex::new(offset)), cx);
                            }
                        }),
                    )
                    .child(
                        canvas(
                            move |bounds, _, _| state.set(bounds),
                            move |bounds, _, window, _| {
                                let center = bounds.origin.y + bounds.size.height / 2.;
                                window.paint_quad(fill(
                                    Bounds::new(
                                        point(bounds.origin.x, center),
                                        size(bounds.size.width, px(1.)),
                                    ),
                                    line,
                                ));
                                for step in 0..=4 {
                                    let tick = bounds.origin.x
                                        + (bounds.size.width - px(1.)) * step as f32 / 4.;
                                    window.paint_quad(fill(
                                        Bounds::new(
                                            point(tick, center - px(3.)),
                                            size(px(1.), px(7.)),
                                        ),
                                        line,
                                    ));
                                }
                                let (start, end) = if wrap {
                                    let handle = scroll.0.borrow();
                                    let first =
                                        (-handle.base_handle.offset().y / ROW).max(0.0) as usize;
                                    let rows = (handle.base_handle.bounds().size.height / ROW)
                                        .ceil()
                                        .max(1.0)
                                        as usize;
                                    (first * columns, (first + rows) * columns)
                                } else {
                                    (linear_start, linear_start + columns)
                                };
                                let start = start.min(sequence.symbols().len());
                                let end = end.min(sequence.symbols().len());
                                if let Some(range) = sequence.residues_in_symbols(start..end) {
                                    paint_overview_range(
                                        bounds,
                                        range,
                                        length,
                                        center + px(4.),
                                        px(5.),
                                        viewport,
                                        window,
                                    );
                                }
                                if let Some(range) = selection {
                                    paint_overview_range(
                                        bounds,
                                        range,
                                        length,
                                        center - px(3.),
                                        px(7.),
                                        accent,
                                        window,
                                    );
                                }
                            },
                        )
                        .size_full(),
                    ),
            )
            .child(
                div()
                    .text_xs()
                    .text_color(cx.theme().muted_foreground)
                    .child(length.to_string()),
            )
    }
}

fn paint_overview_range(
    bounds: Bounds<Pixels>,
    range: ResidueRange,
    total: usize,
    y: Pixels,
    height: Pixels,
    color: Hsla,
    window: &mut Window,
) {
    let fraction = range.start().offset() as f32 / total as f32;
    let width = (bounds.size.width * range.len() as f32 / total as f32).max(px(2.));
    let x = bounds.origin.x + bounds.size.width * fraction;
    let width = width.min(bounds.right() - x);
    window.paint_quad(fill(Bounds::new(point(x, y), size(width, height)), color));
}

fn sequence_row(
    sequence: &ProteinSequence,
    start: usize,
    columns: usize,
    mono: gpui::SharedString,
    view: &ProteinViewer,
    entity: gpui::Entity<ProteinViewer>,
    cx: &App,
) -> Div {
    let end = (start + columns).min(sequence.symbols().len());
    let row = start.min(end)..end;
    let residues = sequence.residues_in_symbols(row.clone());
    let theme = cx.theme();
    let mut text = String::new();
    let mut highlights: Vec<(std::ops::Range<usize>, HighlightStyle)> = Vec::new();
    let mut offsets = Vec::with_capacity(row.len());
    for (column, offset) in row.enumerate() {
        let symbol = sequence.symbols()[offset];
        if column > 0 && (view.three_letters || column % GROUP == 0) {
            text.push(' ');
        }
        let start = text.len();
        if view.three_letters {
            text.push_str(properties::three_letter(symbol));
        } else {
            text.push(symbol as char);
        }
        let residue = sequence.residue_at_symbol(offset);
        offsets.push((start, residue));
        let selected = residue
            .is_some_and(|residue| view.selection.is_some_and(|range| range.contains(residue)));
        let matched = residue.is_some_and(|residue| {
            let position = view
                .matches
                .partition_point(|range| range.end() <= residue.offset());
            view.matches
                .get(position)
                .is_some_and(|range| range.contains(residue))
        });
        let style = HighlightStyle {
            color: if selected {
                Some(theme.primary_foreground)
            } else {
                residue_color(symbol, view.residue_color, cx)
            },
            background_color: if selected {
                Some(theme.primary)
            } else if matched {
                Some(theme.accent)
            } else {
                None
            },
            ..Default::default()
        };
        if style != HighlightStyle::default() {
            if let Some((previous, previous_style)) = highlights.last_mut()
                && *previous_style == style
                && previous.end == start
            {
                previous.end = text.len();
            } else {
                highlights.push((start..text.len(), style));
            }
        }
    }

    let text = StyledText::new(text).with_highlights(highlights);
    let layout = text.layout().clone();
    let hit = Rc::new(move |point: Point<Pixels>| {
        let index = layout.index_for_position(point).ok()?;
        let column = offsets.partition_point(|(start, _)| *start <= index);
        offsets
            .get(column.checked_sub(1)?)
            .and_then(|(_, residue)| *residue)
    });
    let click_hit = hit.clone();
    let click_entity = entity.downgrade();
    let drag_entity = entity.downgrade();
    let up_entity = entity.downgrade();
    div()
        .h(ROW)
        .flex()
        .items_center()
        .gap(px(8.))
        .border_b_1()
        .border_color(theme.border)
        .font_family(mono)
        .text_size(TEXT_SIZE)
        .child(
            div()
                .w(LABEL)
                .flex_shrink_0()
                .text_right()
                .text_color(theme.muted_foreground)
                .child(
                    residues
                        .map(|range| range.start().one_based().to_string())
                        .unwrap_or_default(),
                ),
        )
        .child(
            div()
                .flex_1()
                .min_w_0()
                .overflow_hidden()
                .whitespace_nowrap()
                .cursor_text()
                .on_mouse_down(
                    MouseButton::Left,
                    move |event: &gpui::MouseDownEvent, window, cx| {
                        if let Some(residue) = click_hit(event.position) {
                            let _ = click_entity.update(cx, |this, cx| {
                                window.focus(&this.focus, cx);
                                this.dragging = true;
                                this.set_residue(residue, event.modifiers.shift, cx);
                            });
                        }
                    },
                )
                .on_mouse_move(move |event: &gpui::MouseMoveEvent, _, cx| {
                    if let Some(residue) = hit(event.position).filter(|_| event.dragging()) {
                        let _ = drag_entity.update(cx, |this, cx| {
                            if this.dragging {
                                this.set_residue(residue, true, cx);
                            }
                        });
                    }
                })
                .on_mouse_up(MouseButton::Left, move |_, _, cx| {
                    let _ = up_entity.update(cx, |this, _| this.dragging = false);
                })
                .child(text),
        )
        .child(
            div()
                .w(LABEL)
                .flex_shrink_0()
                .text_color(theme.muted_foreground)
                .child(
                    residues
                        .map(|range| range.end().to_string())
                        .unwrap_or_default(),
                ),
        )
}

fn residue_color(symbol: u8, coloring: ResidueColor, cx: &App) -> Option<Hsla> {
    let theme = cx.theme();
    let symbol = symbol.to_ascii_uppercase();
    if !symbol.is_ascii_alphabetic() {
        return Some(theme.muted_foreground);
    }
    match coloring {
        ResidueColor::Plain => None,
        ResidueColor::Polarity => match symbol {
            b'D' | b'E' => Some(theme.chart_3),
            b'R' | b'K' | b'H' => Some(theme.chart_1),
            b'N' | b'Q' | b'C' | b'S' | b'T' | b'Y' => Some(theme.chart_2),
            _ => None,
        },
        ResidueColor::Charge => properties::side_chain_charge(symbol, 7.0).and_then(|charge| {
            if charge >= 0.05 {
                Some(theme.chart_1)
            } else if charge <= -0.05 {
                Some(theme.chart_3)
            } else {
                None
            }
        }),
        ResidueColor::Hydropathy => properties::hydropathy(symbol).and_then(|value| {
            if value >= 1.0 {
                Some(theme.chart_2)
            } else if value <= -1.0 {
                Some(theme.chart_1)
            } else {
                None
            }
        }),
    }
}
