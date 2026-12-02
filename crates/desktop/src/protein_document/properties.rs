use crate::ui;
use cargogene_protein::{ProteinSequence, ResidueRange, properties::ProteinStats};
use cargogene_protein_workbench::{
    Profile, ProfileParameters, Property, profile, save, write_profile_csv,
};
use gpui::{component::ActiveTheme, prelude::FluentBuilder, *};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

pub(super) struct PropertiesView {
    input: Option<(ProteinSequence, Option<ResidueRange>)>,
    parameters: ProfileParameters,
    result: Option<(ProteinStats, Arc<Profile>)>,
    status: Option<String>,
    cancel: Option<Arc<AtomicBool>>,
}

impl PropertiesView {
    pub fn new() -> Self {
        Self {
            input: None,
            parameters: ProfileParameters {
                property: Property::Hydropathy,
                ph: 7.0,
                window: 1,
            },
            result: None,
            status: None,
            cancel: None,
        }
    }

    pub fn set_input(
        &mut self,
        sequence: ProteinSequence,
        range: Option<ResidueRange>,
        cx: &mut Context<Self>,
    ) {
        let next = (sequence, range);
        if self.input.as_ref() != Some(&next) {
            self.input = Some(next);
            self.calculate(cx);
        }
    }

    fn calculate(&mut self, cx: &mut Context<Self>) {
        if let Some(flag) = self.cancel.take() {
            flag.store(true, Ordering::Relaxed);
        }
        let Some((sequence, range)) = self.input.clone() else {
            return;
        };
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        self.result = None;
        self.status = Some("Calculating properties…".into());
        let marker = cancel.clone();
        let parameters = self.parameters;
        let task = cx.background_executor().spawn(async move {
            let symbols = range
                .and_then(|range| sequence.slice(range))
                .unwrap_or_else(|| sequence.symbols());
            let offset = range.map_or(0, |range| range.start().offset());
            let profile = profile(symbols, offset, parameters, &cancel)?;
            Ok::<_, std::io::Error>((
                ProteinStats::calculate(symbols, parameters.ph),
                Arc::new(profile),
            ))
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if marker.load(Ordering::Relaxed) {
                    return;
                }
                this.cancel = None;
                match result {
                    Ok(result) => {
                        this.status = None;
                        this.result = Some(result);
                    }
                    Err(error) => this.status = Some(error.to_string()),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn export(&mut self, _: &ClickEvent, _: &mut Window, cx: &mut Context<Self>) {
        let Some((sequence, selection)) = self.input.clone() else {
            return;
        };
        let parameters = self.parameters;
        let directory = std::env::current_dir().unwrap_or_else(|_| std::env::temp_dir());
        let picker = cx.prompt_for_new_path(&directory, Some("protein-properties.csv"));
        cx.spawn(async move |entity, cx| {
            let result = async {
                let path = picker
                    .await
                    .map_err(|error| error.to_string())?
                    .map_err(|error| error.to_string())?;
                let Some(path) = path else { return Ok(None) };
                cx.background_executor()
                    .spawn(async move {
                        let symbols = selection
                            .and_then(|range| sequence.slice(range))
                            .unwrap_or_else(|| sequence.symbols());
                        let offset = selection.map_or(0, |range| range.start().offset());
                        save(&path, |output| {
                            write_profile_csv(
                                symbols,
                                offset,
                                parameters,
                                &AtomicBool::new(false),
                                output,
                            )
                        })?;
                        Ok::<_, std::io::Error>(Some(format!("Saved {}", path.display())))
                    })
                    .await
                    .map_err(|error| error.to_string())
            }
            .await;
            let _ = entity.update(cx, |this, cx| {
                match result {
                    Ok(Some(message)) | Err(message) => this.status = Some(message),
                    Ok(None) => {}
                }
                cx.notify();
            });
        })
        .detach();
    }
}

impl Drop for PropertiesView {
    fn drop(&mut self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
    }
}

impl Render for PropertiesView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let parameters = self.parameters;
        let selection = self.input.as_ref().and_then(|(_, range)| *range);
        div()
            .id("protein-properties")
            .flex_1()
            .min_h_0()
            .min_w_0()
            .overflow_y_scroll()
            .flex()
            .flex_col()
            .gap(px(12.))
            .py(px(10.))
            .child(
                div()
                    .text_color(cx.theme().muted_foreground)
                    .child(selection.map_or_else(
                        || "Entire protein".to_owned(),
                        |range| format!("Residues {range}"),
                    )),
            )
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap(px(6.))
                    .items_center()
                    .children(
                        [Property::Hydropathy, Property::Charge, Property::ResiduePi]
                            .into_iter()
                            .map(|property| {
                                ui::tab_button(
                                    property.label(),
                                    property.label(),
                                    parameters.property == property,
                                    cx.listener(move |this, _, _, cx| {
                                        this.parameters.property = property;
                                        this.calculate(cx);
                                    }),
                                    cx,
                                )
                            }),
                    ),
            )
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap(px(6.))
                    .items_center()
                    .child(format!("pH {:.1}", parameters.ph))
                    .child(ui::action_button(
                        "ph-lower",
                        "−",
                        cx.listener(|this, _, _, cx| {
                            this.parameters.ph = (this.parameters.ph - 0.5).max(0.0);
                            this.calculate(cx);
                        }),
                        cx,
                    ))
                    .child(ui::action_button(
                        "ph-raise",
                        "+",
                        cx.listener(|this, _, _, cx| {
                            this.parameters.ph = (this.parameters.ph + 0.5).min(14.0);
                            this.calculate(cx);
                        }),
                        cx,
                    ))
                    .child(
                        div()
                            .pl(px(8.))
                            .child(format!("Window {} aa", parameters.window)),
                    )
                    .child(ui::action_button(
                        "window-lower",
                        "−",
                        cx.listener(|this, _, _, cx| {
                            this.parameters.window =
                                this.parameters.window.saturating_sub(2).max(1);
                            this.calculate(cx);
                        }),
                        cx,
                    ))
                    .child(ui::action_button(
                        "window-raise",
                        "+",
                        cx.listener(|this, _, _, cx| {
                            this.parameters.window = (this.parameters.window + 2).min(101);
                            this.calculate(cx);
                        }),
                        cx,
                    ))
                    .child(ui::action_button(
                        "export-property-data",
                        "Export CSV…",
                        cx.listener(Self::export),
                        cx,
                    )),
            )
            .when_some(self.status.clone(), |pane, status| {
                pane.child(ui::status_bar(status, cx))
            })
            .when_some(self.result.as_ref(), |pane, (stats, profile)| {
                pane.child(plot(profile.clone(), cx))
                    .child(statistics(stats, parameters.ph, cx))
            })
    }
}

fn plot(profile: Arc<Profile>, cx: &App) -> impl IntoElement {
    let accent = cx.theme().primary;
    let guide = cx.theme().border;
    let first = profile.first_position;
    let end = first + profile.residue_count.saturating_sub(1);
    div()
        .flex()
        .flex_col()
        .w_full()
        .gap(px(4.))
        .when(profile.samples.is_empty(), |plot| {
            plot.child("No values for this range.")
        })
        .when(!profile.samples.is_empty(), |plot| {
            let tick = |value| format!("{value:.2}");
            let lower = profile.lower;
            plot.child(tick(profile.upper))
                .child(
                    canvas(
                        |_, _, _| (),
                        move |bounds, (), window, _| {
                            let x = |position: usize| {
                                let relative = position.saturating_sub(profile.first_position)
                                    as f32
                                    / profile.residue_count.saturating_sub(1).max(1) as f32;
                                bounds.left() + bounds.size.width * relative
                            };
                            let y = |value: f64| {
                                let relative = ((profile.upper - value)
                                    / (profile.upper - profile.lower))
                                    as f32;
                                bounds.top() + px(2.) + (bounds.size.height - px(4.)) * relative
                            };
                            let mut grid = PathBuilder::stroke(px(1.));
                            for fraction in [0.0, 0.5, 1.0] {
                                let y = bounds.top() + bounds.size.height * fraction;
                                grid.move_to(point(bounds.left(), y));
                                grid.line_to(point(bounds.right(), y));
                            }
                            if let Ok(path) = grid.build() {
                                window.paint_path(path, guide);
                            }
                            let mut line = PathBuilder::stroke(px(1.5));
                            let mut spread = PathBuilder::stroke(px(1.));
                            let mut previous = None;
                            for sample in &profile.samples {
                                let middle = sample.first + (sample.last - sample.first) / 2;
                                let point = point(x(middle), y(sample.average));
                                if previous.is_some_and(|(last, segment)| {
                                    last + 1 == sample.first
                                        && sample.peptide_segment == Some(segment)
                                }) {
                                    line.line_to(point);
                                } else {
                                    line.move_to(point);
                                }
                                spread.move_to(gpui::point(x(middle), y(sample.high) - px(1.)));
                                spread.line_to(gpui::point(x(middle), y(sample.low) + px(1.)));
                                previous =
                                    sample.peptide_segment.map(|segment| (sample.last, segment));
                            }
                            if let Ok(path) = spread.build() {
                                window.paint_path(path, accent);
                            }
                            if let Ok(path) = line.build() {
                                window.paint_path(path, accent);
                            }
                        },
                    )
                    .w_full()
                    .h(px(140.)),
                )
                .child(tick(lower))
        })
        .child(
            div()
                .flex()
                .justify_between()
                .text_color(cx.theme().muted_foreground)
                .child(first.to_string())
                .child(format!("{end} aa")),
        )
}

fn statistics(stats: &ProteinStats, ph: f64, cx: &App) -> impl IntoElement {
    let decimal = |number: Option<f64>, unit: &str| {
        number.map_or_else(
            || "Unavailable".into(),
            |number| format!("{number:.2}{unit}"),
        )
    };
    let integer = |number: Option<usize>| {
        number.map_or_else(
            || "Unavailable".into(),
            |number| format!("{number} M⁻¹ cm⁻¹"),
        )
    };
    let rows = [
        (
            "Average molecular mass".into(),
            decimal(stats.average_mass_da, " Da"),
        ),
        ("Theoretical pI".into(), decimal(stats.theoretical_pi, "")),
        (
            format!("Net charge at pH {ph:.1}"),
            decimal(stats.net_charge, ""),
        ),
        (
            "Extinction at 280 nm, reduced".into(),
            integer(stats.extinction_reduced),
        ),
        (
            "Extinction at 280 nm, paired cysteines".into(),
            integer(stats.extinction_paired),
        ),
        (
            "A280 at 1 mg/mL, reduced".into(),
            decimal(stats.absorbance_reduced, ""),
        ),
        (
            "A280 at 1 mg/mL, paired cysteines".into(),
            decimal(stats.absorbance_paired, ""),
        ),
    ];
    let counts = format!(
        "{} residues · {} gaps · {} stops · {} unsupported",
        stats.residues, stats.gaps, stats.stops, stats.unsupported,
    );
    div().flex().flex_col().gap(px(4.))
        .child(div().text_color(cx.theme().muted_foreground).child(counts))
        .children(rows.into_iter().map(|(label, value)| {
            div().flex().justify_between().gap(px(12.)).py(px(3.))
                .border_b_1().border_color(cx.theme().border).child(label).child(value)
        }))
        .child(div().flex().flex_wrap().gap(px(14.)).py(px(8.)).children(
            stats.composition.into_iter().enumerate().filter(|&(_, count)| count > 0)
                .map(|(letter, count)| div().child(format!("{}  {count}", char::from(b'A' + letter as u8)))),
        ))
        .child(div().text_color(cx.theme().muted_foreground).child(
            "Unmodified linear peptide. Mass uses average residue masses. Charge and pI use the Bjellqvist model.",
        ))
}
