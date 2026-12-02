//! Draw and inspect the predicted aligned error matrix.

use super::StructureView;
use cargogene_structure::Pae;
use gpui::{component::ActiveTheme, prelude::FluentBuilder, *};
use std::{cell::Cell, rc::Rc, sync::Arc};

#[derive(Default)]
pub(super) struct Panel {
    bounds: Rc<Cell<Option<Bounds<Pixels>>>>,
    hover: Option<(usize, usize, f32)>,
}

impl Panel {
    fn hover(&mut self, position: Point<Pixels>, pae: &Pae) -> bool {
        let next = self.bounds.get().and_then(|bounds| {
            if !bounds.contains(&position) {
                return None;
            }
            let scale = pae.size() as f32 / f32::from(bounds.size.width);
            let relative = position - bounds.origin;
            let row = (f32::from(relative.y) * scale).floor() as usize;
            let column = (f32::from(relative.x) * scale).floor() as usize;
            Some((row, column, pae.get(row, column)?))
        });
        if next == self.hover {
            return false;
        }
        self.hover = next;
        true
    }
}

pub(super) fn panel(
    pae: Arc<Pae>,
    view: &Panel,
    cx: &mut Context<StructureView>,
) -> impl IntoElement {
    let size = pae.size();
    let maximum = pae.maximum();
    let selected = view.hover;
    let bounds = view.bounds.clone();
    let values = pae.clone();
    let plot = div()
        .id("structure-pae-plot")
        .relative()
        .flex_1()
        .min_h_0()
        .on_mouse_move(cx.listener(move |view, event: &MouseMoveEvent, _, cx| {
            if view.pae_panel.hover(event.position, &values) {
                cx.notify();
            }
        }))
        .on_mouse_exit(cx.listener(|view, _: &MouseExitEvent, _, cx| {
            if view.pae_panel.hover.take().is_some() {
                cx.notify();
            }
        }))
        .child(
            canvas(
                |bounds, _, _| matrix_bounds(bounds),
                move |_, grid, window, _| {
                    bounds.set(grid);
                    if let Some(grid) = grid {
                        paint(&pae, grid, selected, window);
                    }
                },
            )
            .absolute()
            .size_full(),
        );
    div().flex().flex_1().min_h_0().flex_col().gap(px(5.0)).px(px(8.0)).pb(px(8.0))
        .child(div().text_size(px(13.0)).child("Predicted aligned error"))
        .child(div().text_size(px(12.0)).text_color(cx.theme().muted_foreground)
            .child(format!("{size} modeled residues · 0–{maximum:.1} Å")))
        .child(plot)
        .child(div().text_size(px(12.0)).text_color(cx.theme().muted_foreground)
            .child("Rows show the assessed residue. Columns show the alignment residue. Darker cells show lower error."))
        .child(div().h(px(18.0)).text_size(px(12.0)).text_color(cx.theme().foreground)
            .when_some(selected, |this, (row, column, value)| {
                this.child(format!("Assessed residue {} · Alignment residue {} · {value:.2} Å", row + 1, column + 1))
            }))
}

fn matrix_bounds(bounds: Bounds<Pixels>) -> Option<Bounds<Pixels>> {
    let dimensions = bounds.size.width.min(bounds.size.height) - px(2.0);
    if dimensions < px(1.0) {
        return None;
    }
    let origin = bounds.center() - point(dimensions / 2.0, dimensions / 2.0);
    Some(Bounds::new(origin, size(dimensions, dimensions)))
}

fn paint(
    pae: &Pae,
    bounds: Bounds<Pixels>,
    selected: Option<(usize, usize, f32)>,
    window: &mut Window,
) {
    let dimensions = bounds.size.width;
    let limit = f32::from(dimensions).min(88.0).floor() as usize;
    let samples = pae.size().min(limit);
    let spacing = dimensions / samples as f32;
    let maximum = pae.maximum().max(f32::EPSILON);
    for row in 0..samples {
        let source_row = (2 * row + 1) * pae.size() / (2 * samples);
        for column in 0..samples {
            let source_column = (2 * column + 1) * pae.size() / (2 * samples);
            let Some(value) = pae.get(source_row, source_column) else {
                continue;
            };
            let ratio = (value / maximum).clamp(0.0, 1.0);
            let color = mix(0x174d45, 0xeff4dd, ratio);
            let cell = Bounds::new(
                bounds.origin + point(spacing * column as f32, spacing * row as f32),
                size(spacing + px(0.15), spacing + px(0.15)),
            );
            window.paint_quad(fill(cell, rgb(color)));
        }
    }
    if let Some((row, column, _)) = selected {
        let spacing = dimensions / pae.size() as f32;
        let offset = point(
            spacing * (column as f32 + 0.5),
            spacing * (row as f32 + 0.5),
        );
        let color = rgb(0xb8753a);
        let vertical = Bounds::new(
            bounds.origin + point(offset.x, px(0.0)),
            size(px(1.0), dimensions),
        );
        let horizontal = Bounds::new(
            bounds.origin + point(px(0.0), offset.y),
            size(dimensions, px(1.0)),
        );
        window.paint_quad(fill(vertical, color));
        window.paint_quad(fill(horizontal, color));
    }
}

fn mix(low: u32, high: u32, ratio: f32) -> u32 {
    [16, 8, 0]
        .into_iter()
        .map(|shift| {
            let low_channel = ((low >> shift) & 255) as f32;
            let high_channel = ((high >> shift) & 255) as f32;
            ((low_channel + (high_channel - low_channel) * ratio).round() as u32) << shift
        })
        .fold(0, |color, channel| color | channel)
}
