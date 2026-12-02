use std::{cell::Cell, rc::Rc};

use cargogene_protein::{FeatureKind, FeatureLocation, ProteinFeature, ResidueIndex, ResidueRange};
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

use super::{Editor, ProteinViewer};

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

#[derive(Clone, Copy, Debug)]
enum Lane {
    Domains,
    Sites,
    Processing,
    Regions,
    Variants,
    Exons,
}

impl Lane {
    const ALL: [Self; LANES] = [
        Self::Domains,
        Self::Sites,
        Self::Processing,
        Self::Regions,
        Self::Variants,
        Self::Exons,
    ];

    fn from_feature(kind: &FeatureKind) -> Self {
        match kind {
            FeatureKind::Domain | FeatureKind::Family | FeatureKind::Repeat => Self::Domains,
            FeatureKind::Chain | FeatureKind::Cleavage => Self::Processing,
            FeatureKind::Transmembrane
            | FeatureKind::Disorder
            | FeatureKind::LowComplexity
            | FeatureKind::SecondaryStructure => Self::Regions,
            FeatureKind::Variant => Self::Variants,
            FeatureKind::Exon => Self::Exons,
            _ => Self::Sites,
        }
    }

    fn label(self) -> &'static str {
        match self {
            Self::Domains => "Domains",
            Self::Sites => "Sites",
            Self::Processing => "Processing",
            Self::Regions => "Regions",
            Self::Variants => "Variants",
            Self::Exons => "Exons",
        }
    }

    fn color(self, cx: &App) -> Hsla {
        let theme = cx.theme();
        match self {
            Self::Domains => theme.chart_1,
            Self::Sites => theme.chart_2,
            Self::Processing => theme.chart_3,
            Self::Regions => theme.chart_4,
            Self::Variants => theme.chart_5,
            Self::Exons => theme.muted_foreground,
        }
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
    Connector,
}

struct LaneData {
    marks: Vec<FeatureMark>,
    density: Option<[usize; LANE_BUCKETS]>,
    detailed: bool,
}

impl LaneData {
    fn new() -> Self {
        Self {
            marks: Vec::new(),
            density: None,
            detailed: true,
        }
    }

    fn push(&mut self, index: usize, location: &FeatureLocation, total: usize) {
        let Some(range) = location.bounds().filter(|range| range.end() <= total) else {
            return;
        };
        if self.marks.len() > LANE_BUCKETS && self.detailed {
            self.detailed = false;
            for mark in self.marks.drain(..) {
                Self::count(&mut self.density, mark.range, total);
            }
        }
        if !self.detailed {
            Self::count(&mut self.density, range, total);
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
                push(range, MarkShape::Connector);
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

    fn count(density: &mut Option<[usize; LANE_BUCKETS]>, range: ResidueRange, total: usize) {
        let density = density.get_or_insert([0; LANE_BUCKETS]);
        let start = range.start().offset() * LANE_BUCKETS / total;
        let end = (range.end() - 1) * LANE_BUCKETS / total;
        for bin in &mut density[start..=end] {
            *bin += 1;
        }
    }

    fn render(
        self,
        lane: Lane,
        length: usize,
        selected: Option<usize>,
        cx: &Context<ProteinViewer>,
    ) -> Div {
        let color = lane.color(cx);
        let selected_color = cx.theme().primary;
        let rule = cx.theme().border;
        let frame = Rc::new(Cell::new(Bounds::default()));
        let target = frame.clone();
        let data = Rc::new(self);
        let use_data = data.clone();
        div()
            .flex()
            .items_center()
            .h(px(20.))
            .child(
                div()
                    .w(LANE_LABEL)
                    .flex_shrink_0()
                    .text_xs()
                    .text_color(cx.theme().muted_foreground)
                    .child(lane.label()),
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
                            if bounds.size.width <= px(0.) {
                                return;
                            }
                            let fraction = ((event.position.x - bounds.origin.x)
                                / bounds.size.width)
                                .clamp(0.0, 1.0);
                            let position = (fraction as f64 * length as f64).floor() as usize;
                            let residue = ResidueIndex::new(position.min(length.saturating_sub(1)));
                            let hit = data
                                .marks
                                .iter()
                                .rev()
                                .find(|mark| mark.range.contains(residue))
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
                                if let Some(density) = use_data.density {
                                    let largest = density.iter().copied().max().unwrap_or(1).max(1);
                                    let width = bounds.size.width / LANE_BUCKETS as f32;
                                    for (index, count) in density
                                        .into_iter()
                                        .enumerate()
                                        .filter(|(_, count)| *count != 0)
                                    {
                                        let height = px(3. + 10. * count as f32 / largest as f32);
                                        let x = bounds.origin.x + width * index as f32;
                                        window.paint_quad(fill(
                                            Bounds::new(
                                                point(x, middle - height / 2.),
                                                size(width, height),
                                            ),
                                            color,
                                        ));
                                    }
                                } else {
                                    for mark in &use_data.marks {
                                        let start =
                                            mark.range.start().offset() as f32 / length as f32;
                                        let span = mark.range.len() as f32 / length as f32;
                                        let (minimum, height) = match mark.shape {
                                            MarkShape::Span => (px(3.), px(8.)),
                                            MarkShape::Site => (px(3.), px(13.)),
                                            MarkShape::Connector => (px(1.), px(1.)),
                                        };
                                        let x = bounds.origin.x + bounds.size.width * start;
                                        let width = (bounds.size.width * span)
                                            .max(minimum)
                                            .min(bounds.right() - x);
                                        let paint = if selected == Some(mark.index) {
                                            selected_color
                                        } else {
                                            color
                                        };
                                        window.paint_quad(fill(
                                            Bounds::new(
                                                point(x, middle - height / 2.),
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
            )
    }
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
        let length = record.sequence.len();
        if length == 0 || record.features.is_empty() {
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
            let lane = Lane::from_feature(&feature.kind);
            counts[lane as usize] += 1;
            lane_data[lane as usize].push(index, &feature.location, length);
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
                            .then(|| data.render(lane, length, self.feature_index, cx))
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
                            .selected(self.feature_sort == sort);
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
                            "Rename",
                            cx.listener(move |this, _, window, cx| {
                                this.begin_edit(Editor::Annotation(Some(index)), window, cx);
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
