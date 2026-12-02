use std::{cell::Cell, rc::Rc};

use cargogene_protein::{
    FeatureGroup as Lane, FeatureLocation, ProteinFeature, ResidueAxis, ResidueIndex, ResidueRange,
};
use gpui::prelude::FluentBuilder;
use gpui::{
    App, Bounds, Context, Div, Hsla, InteractiveElement, MouseButton, ParentElement, Styled,
    canvas,
    component::{
        ActiveTheme, Selectable, Sizable,
        button::{Button, ButtonVariants},
        input::Input,
    },
    div, fill, point, px, size, uniform_list,
};

use super::{EditTarget, ProteinViewer};

const ROW: gpui::Pixels = px(29.);
const LANE_LABEL: gpui::Pixels = px(104.);
const LANES: usize = 6;
const LANE_BUCKETS: usize = 160;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum Sort {
    #[default]
    Position,
    Type,
    Name,
    Source,
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Tracks {
    overridden: [Option<bool>; LANES],
}

impl Tracks {
    fn active(self, lane: Lane, defaults: [bool; LANES]) -> bool {
        self.overridden[lane as usize].unwrap_or(defaults[lane as usize])
    }

    fn toggle(&mut self, lane: Lane, defaults: [bool; LANES]) {
        self.overridden[lane as usize] = Some(!self.active(lane, defaults));
    }
}

fn lane_color(lane: Lane, cx: &App) -> Hsla {
    let theme = cx.theme();
    match lane {
        Lane::Domains => theme.chart_1,
        Lane::Sites => theme.chart_2,
        Lane::Processing => theme.chart_3,
        Lane::Regions => theme.chart_4,
        Lane::Variants => theme.chart_5,
        Lane::Exons => theme.muted_foreground,
    }
}

struct FeatureMark {
    index: usize,
    range: ResidueRange,
    shape: MarkShape,
}

#[derive(Clone, Copy)]
enum MarkShape {
    Span,
    Site,
    Bond,
    Connector,
}

struct LaneData {
    marks: Vec<FeatureMark>,
    density: Option<Box<[usize; LANE_BUCKETS]>>,
}

impl LaneData {
    fn new() -> Self {
        Self {
            marks: Vec::new(),
            density: None,
        }
    }

    fn push(&mut self, index: usize, features: &[ProteinFeature], total: usize) {
        let location = &features[index].location;
        let Some(range) = location.bounds().filter(|range| range.end() <= total) else {
            return;
        };
        if let Some(bins) = &mut self.density {
            location.count_bins(total, bins);
            return;
        }
        let new_marks = match location {
            FeatureLocation::Span(_) | FeatureLocation::Site(_) => 1,
            FeatureLocation::Bond(_, _) => 3,
            FeatureLocation::Segments(segments) => segments.len().saturating_add(1),
            FeatureLocation::Unmapped(_) => 0,
        };
        if self.marks.len().saturating_add(new_marks) > LANE_BUCKETS {
            let mut bins = Box::new([0; LANE_BUCKETS]);
            // The marks for one feature are consecutive.
            self.marks.dedup_by_key(|mark| mark.index);
            for mark in self.marks.drain(..) {
                features[mark.index].location.count_bins(total, &mut bins);
            }
            location.count_bins(total, &mut bins);
            self.density = Some(bins);
            return;
        }
        let mut push = |range, shape| {
            self.marks.push(FeatureMark {
                index,
                range,
                shape,
            })
        };
        match location {
            FeatureLocation::Span(range) => push(*range, MarkShape::Span),
            FeatureLocation::Site(_) => push(range, MarkShape::Site),
            FeatureLocation::Bond(a, b) => {
                push(range, MarkShape::Bond);
                push(ResidueRange::single(*a).unwrap_or(range), MarkShape::Site);
                push(ResidueRange::single(*b).unwrap_or(range), MarkShape::Site);
            }
            FeatureLocation::Segments(segments) => {
                push(range, MarkShape::Connector);
                for span in segments {
                    push(*span, MarkShape::Span);
                }
            }
            FeatureLocation::Unmapped(_) => {}
        }
    }

    fn render(
        self,
        lane: Lane,
        axis: ResidueAxis,
        selected: Option<usize>,
        cx: &Context<ProteinViewer>,
    ) -> Div {
        let length = axis.residue_count();
        let color = lane_color(lane, cx);
        let selected_color = cx.theme().primary;
        let rule = cx.theme().border;
        let frame = Rc::new(Cell::new(Bounds::default()));
        let target = frame.clone();
        let data = Rc::new(self);
        let use_data = data.clone();
        axis_row(
            lane.label(),
            String::new(),
            px(20.),
            div()
                .flex_1()
                .min_w_0()
                .h_full()
                .cursor_pointer()
                .on_mouse_down(
                    MouseButton::Left,
                    cx.listener(move |this, event: &gpui::MouseDownEvent, _, cx| {
                        let bounds = target.get();
                        if bounds.size.width <= px(0.) {
                            return;
                        }
                        let fraction = ((event.position.x - bounds.origin.x) / bounds.size.width)
                            .clamp(0.0, 1.0);
                        let position = (fraction as f64 * length as f64).floor() as usize;
                        let residue = ResidueIndex::new(position.min(length.saturating_sub(1)));
                        let hit = data
                            .marks
                            .iter()
                            .rev()
                            .find(|mark| {
                                mark.horizontal_bounds(bounds, axis)
                                    .contains(&event.position.x)
                            })
                            .map(|mark| mark.index);
                        if let Some(index) = hit {
                            this.show_feature(index, cx);
                        } else {
                            this.select(ResidueRange::single(residue), cx);
                        }
                    }),
                )
                .child(
                    canvas(
                        move |bounds, _, _| frame.set(bounds),
                        move |bounds, _, window, _| {
                            let middle = bounds.origin.y + bounds.size.height / 2.;
                            window.paint_quad(fill(
                                Bounds::new(
                                    point(bounds.origin.x, middle),
                                    size(bounds.size.width, px(1.)),
                                ),
                                rule,
                            ));
                            if let Some(density) = &use_data.density {
                                let bars = density.iter().copied().enumerate().filter_map(
                                    |(index, count)| {
                                        if count == 0 {
                                            return None;
                                        }
                                        axis.bin_cells(index, LANE_BUCKETS)
                                            .map(|cells| (axis.span(cells), count))
                                    },
                                );
                                let largest =
                                    bars.clone().map(|(_, count)| count).max().unwrap_or(1);
                                for (edges, count) in bars {
                                    let height = px(3. + 10. * count as f32 / largest as f32);
                                    let start = plot_position(bounds, edges.start);
                                    let end = plot_position(bounds, edges.end);
                                    window.paint_quad(fill(
                                        Bounds::new(
                                            point(start, middle - height / 2.),
                                            size(end - start, height),
                                        ),
                                        color,
                                    ));
                                }
                            } else {
                                for mark in &use_data.marks {
                                    let segment = mark.horizontal_bounds(bounds, axis);
                                    let height = match mark.shape {
                                        MarkShape::Span => px(8.),
                                        MarkShape::Site => px(13.),
                                        MarkShape::Bond | MarkShape::Connector => px(1.),
                                    };
                                    let width = segment.end - segment.start;
                                    let paint = if selected == Some(mark.index) {
                                        selected_color
                                    } else {
                                        color
                                    };
                                    window.paint_quad(fill(
                                        Bounds::new(
                                            point(segment.start, middle - height / 2.),
                                            size(width, height),
                                        ),
                                        paint,
                                    ));
                                }
                            }
                        },
                    )
                    .size_full(),
                ),
            cx,
        )
    }
}

impl FeatureMark {
    fn horizontal_bounds(
        &self,
        bounds: Bounds<gpui::Pixels>,
        axis: ResidueAxis,
    ) -> std::ops::Range<gpui::Pixels> {
        let edges = match self.shape {
            MarkShape::Site => {
                let center = plot_position(bounds, axis.center(self.range.start()));
                return center - px(1.5)..center + px(1.5);
            }
            MarkShape::Bond => {
                let last = ResidueIndex::new(self.range.end() - 1);
                axis.center(self.range.start())..axis.center(last)
            }
            MarkShape::Span | MarkShape::Connector => axis.span(self.range),
        };
        plot_position(bounds, edges.start)..plot_position(bounds, edges.end)
    }
}

fn plot_position(bounds: Bounds<gpui::Pixels>, fraction: f64) -> gpui::Pixels {
    bounds.origin.x + bounds.size.width * fraction as f32
}

pub(super) fn axis_row(
    label: &str,
    end: String,
    height: gpui::Pixels,
    plot: impl gpui::IntoElement,
    cx: &App,
) -> Div {
    div()
        .flex()
        .items_center()
        .h(height)
        .child(
            div()
                .w(LANE_LABEL)
                .flex_shrink_0()
                .text_xs()
                .text_color(cx.theme().muted_foreground)
                .child(label.to_owned()),
        )
        .child(plot)
        .child(
            div()
                .w(px(60.))
                .flex_shrink_0()
                .text_xs()
                .text_right()
                .text_color(cx.theme().muted_foreground)
                .child(end),
        )
}

impl ProteinViewer {
    fn show_feature(&mut self, index: usize, cx: &mut Context<Self>) {
        let Some(feature) = self
            .active_record()
            .and_then(|record| record.features.get(index))
        else {
            return;
        };
        let range = feature.location.bounds();
        self.feature_index = Some(index);
        self.select(range, cx);
    }

    pub(super) fn track_lanes(&self, cx: &Context<Self>) -> Div {
        let Some(record) = self.active_record() else {
            return div();
        };
        let Some(axis) = ResidueAxis::new(record.sequence.len()) else {
            return div();
        };
        let length = axis.residue_count();
        if record.features.is_empty() {
            return div();
        }
        let query = self.filter.read(cx).value().trim().to_ascii_lowercase();
        let mut counts = [0; LANES];
        let mut lane_data: [LaneData; LANES] = std::array::from_fn(|_| LaneData::new());
        for (index, feature) in record.features.iter().enumerate() {
            if feature
                .location
                .bounds()
                .is_none_or(|range| range.end() > length)
                || feature.stale
                || !feature_matches(feature, &query)
            {
                continue;
            }
            let lane = feature.kind.group();
            counts[lane as usize] += 1;
            lane_data[lane as usize].push(index, &record.features, length);
        }
        let mut defaults = [false; LANES];
        for (index, _) in counts
            .iter()
            .enumerate()
            .filter(|(_, count)| **count != 0)
            .take(2)
        {
            defaults[index] = true;
        }
        div()
            .flex()
            .flex_col()
            .when(self.show_tracks, |this| {
                this.child(
                    div()
                        .flex()
                        .flex_wrap()
                        .gap(px(4.))
                        .items_center()
                        .p(px(4.))
                        .bg(cx.theme().muted)
                        .children(
                            Lane::ALL
                                .into_iter()
                                .filter(|lane| counts[*lane as usize] > 0)
                                .map(|lane| {
                                    self.button(
                                        ("protein-track", lane as usize),
                                        lane.label(),
                                        cx.listener(move |this, _, _, cx| {
                                            this.tracks.toggle(lane, defaults);
                                            cx.notify();
                                        }),
                                    )
                                    .selected(self.tracks.active(lane, defaults))
                                }),
                        )
                        .child(div().w(px(250.)).child(Input::new(&self.filter).small())),
                )
            })
            .children(
                Lane::ALL
                    .into_iter()
                    .zip(lane_data)
                    .filter_map(|(lane, data)| {
                        (counts[lane as usize] > 0 && self.tracks.active(lane, defaults))
                            .then(|| data.render(lane, axis, self.feature_index, cx))
                    }),
            )
    }

    pub(super) fn features_pane(&self, cx: &Context<Self>) -> Div {
        let Some(record) = self.active_record() else {
            return div().child("No protein records");
        };
        let query = self.filter.read(cx).value().trim().to_ascii_lowercase();
        let mut indices: Vec<_> = record
            .features
            .iter()
            .enumerate()
            .filter(|(_, feature)| feature_matches(feature, &query))
            .map(|(index, _)| index)
            .collect();
        indices.sort_unstable_by(|&a, &b| {
            let a = &record.features[a];
            let b = &record.features[b];
            match self.feature_sort {
                Sort::Position => a
                    .location
                    .bounds()
                    .is_none()
                    .cmp(&b.location.bounds().is_none())
                    .then_with(|| a.location.bounds().cmp(&b.location.bounds())),
                Sort::Type => a.kind.name().cmp(b.kind.name()),
                Sort::Name => a.label.cmp(&b.label),
                Sort::Source => source(a).cmp(source(b)),
            }
            .then_with(|| a.label.cmp(&b.label))
        });
        let entity = cx.entity().downgrade();
        let headers = [
            ("Feature", Sort::Name, None),
            ("Type", Sort::Type, Some(px(112.))),
            ("Position", Sort::Position, Some(px(100.))),
            ("Source", Sort::Source, Some(px(100.))),
        ];
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .gap(px(4.))
            .child(
                div()
                    .max_w(px(360.))
                    .child(Input::new(&self.filter).small().cleanable(true)),
            )
            .child(
                div().flex().children(headers.into_iter().enumerate().map(
                    |(i, (name, sort, width))| {
                        let button = self
                            .button(
                                ("protein-feature-sort", i),
                                name,
                                cx.listener(move |this, _, _, cx| {
                                    this.feature_sort = sort;
                                    cx.notify();
                                }),
                            )
                            .selected(self.feature_sort == sort)
                            .w_full()
                            .justify_start();
                        div()
                            .when_some(width, |this, width| this.w(width).flex_shrink_0())
                            .when(width.is_none(), |this| this.flex_1().min_w_0())
                            .child(button)
                    },
                )),
            )
            .when(indices.is_empty(), |this| {
                this.child(
                    div()
                        .py(px(16.))
                        .text_color(cx.theme().muted_foreground)
                        .child(if record.features.is_empty() {
                            "No annotations"
                        } else {
                            "No matching annotations"
                        }),
                )
            })
            .child(
                uniform_list("protein-features", indices.len(), move |range, _, app| {
                    let Some(entity) = entity.upgrade() else {
                        return Vec::new();
                    };
                    let viewer = entity.read(app);
                    let Some(record) = viewer.active_record() else {
                        return Vec::new();
                    };
                    range
                        .filter_map(|row| {
                            let index = *indices.get(row)?;
                            let feature = record.features.get(index)?;
                            let action = entity.downgrade();
                            Some(
                                Button::new(("protein-feature-row", index))
                                    .ghost()
                                    .selected(viewer.feature_index == Some(index))
                                    .accessibility_label(format!(
                                        "{} · {} · {} · {}",
                                        feature.label,
                                        feature.kind.name(),
                                        feature.location,
                                        source(feature)
                                    ))
                                    .w_full()
                                    .h(ROW)
                                    .child(
                                        div()
                                            .flex()
                                            .items_center()
                                            .w_full()
                                            .child(
                                                div()
                                                    .flex_1()
                                                    .min_w_0()
                                                    .truncate()
                                                    .child(feature.label.clone()),
                                            )
                                            .child(
                                                div()
                                                    .w(px(112.))
                                                    .flex_shrink_0()
                                                    .truncate()
                                                    .child(feature.kind.name().to_owned()),
                                            )
                                            .child(
                                                div()
                                                    .w(px(100.))
                                                    .flex_shrink_0()
                                                    .truncate()
                                                    .child(feature.location.to_string()),
                                            )
                                            .child(
                                                div()
                                                    .w(px(100.))
                                                    .flex_shrink_0()
                                                    .truncate()
                                                    .child(source(feature).to_owned()),
                                            ),
                                    )
                                    .on_click(move |_, _, cx| {
                                        let _ = action
                                            .update(cx, |this, cx| this.show_feature(index, cx));
                                    }),
                            )
                        })
                        .collect()
                })
                .flex_1()
                .min_h_0()
                .w_full(),
            )
    }

    pub(super) fn feature_inspector(&self, cx: &Context<Self>) -> Div {
        let Some((index, feature)) = self.feature_index.and_then(|index| {
            self.active_record()?
                .features
                .get(index)
                .map(|feature| (index, feature))
        }) else {
            return div();
        };
        let mut details = vec![feature.kind.name().to_owned(), feature.location.to_string()];
        if feature.stale {
            details.push("Review after sequence edit".into());
        }
        if let Some(source) = &feature.source {
            details.push(format!("{} {}", source.database, source.accession));
            if let Some(release) = &source.release {
                details.push(format!("Release {release}"));
            }
        }
        let url = feature
            .source
            .as_ref()
            .and_then(|source| source.url.clone())
            .filter(|url| url.starts_with("https://"));
        div()
            .flex()
            .flex_col()
            .max_h(px(144.))
            .overflow_hidden()
            .flex_shrink_0()
            .border_t_1()
            .border_color(cx.theme().border)
            .py(px(6.))
            .gap(px(4.))
            .child(
                div()
                    .flex()
                    .items_center()
                    .gap(px(4.))
                    .child(
                        div()
                            .flex_1()
                            .min_w_0()
                            .truncate()
                            .font_weight(gpui::FontWeight::SEMIBOLD)
                            .child(feature.label.clone()),
                    )
                    .when(feature.source.is_none(), |this| {
                        this.child(self.button(
                            "protein-feature-edit",
                            "Edit annotation",
                            cx.listener(move |this, _, window, cx| {
                                this.begin_edit(EditTarget::Update(index), window, cx);
                            }),
                        ))
                    })
                    .when_some(url, |this, url| {
                        this.child(self.button(
                            "protein-feature-source",
                            "Open source",
                            move |_, _, cx| cx.open_url(&url),
                        ))
                    })
                    .child(self.button(
                        "protein-feature-close",
                        "Close details",
                        cx.listener(|this, _, _, cx| {
                            this.feature_index = None;
                            cx.notify();
                        }),
                    )),
            )
            .child(
                div()
                    .text_color(cx.theme().muted_foreground)
                    .child(details.join(" · ")),
            )
            .children(feature.description.clone())
            .when(!feature.evidence.is_empty(), |this| {
                this.child(
                    div()
                        .text_color(cx.theme().muted_foreground)
                        .child(feature.evidence.join(" · ")),
                )
            })
    }
}

fn feature_matches(feature: &ProteinFeature, query: &str) -> bool {
    query.is_empty()
        || feature.label.to_ascii_lowercase().contains(query)
        || feature.kind.name().to_ascii_lowercase().contains(query)
        || feature
            .description
            .as_ref()
            .is_some_and(|text| text.to_ascii_lowercase().contains(query))
        || feature
            .evidence
            .iter()
            .any(|evidence| evidence.to_ascii_lowercase().contains(query))
        || feature.source.as_ref().is_some_and(|source| {
            source.database.to_ascii_lowercase().contains(query)
                || source.accession.to_ascii_lowercase().contains(query)
        })
}

fn source(feature: &ProteinFeature) -> &str {
    feature
        .source
        .as_ref()
        .map_or("Local", |source| source.database.as_str())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn marks_use_residue_centers_and_span_boundaries() {
        let axis = ResidueAxis::new(4).unwrap();
        let bounds = Bounds::new(point(px(10.), px(0.)), size(px(400.), px(20.)));
        let position = |shape, start, end| {
            FeatureMark {
                index: 0,
                range: ResidueRange::from_one_based(start, end).unwrap(),
                shape,
            }
            .horizontal_bounds(bounds, axis)
        };

        assert_eq!(position(MarkShape::Site, 4, 4), px(358.5)..px(361.5));
        assert_eq!(position(MarkShape::Bond, 1, 4), px(60.)..px(360.));
        assert_eq!(position(MarkShape::Span, 2, 4), px(110.)..px(410.));
    }
}
