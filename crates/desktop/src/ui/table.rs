use gpui::{
    App, Div, ElementId, InteractiveElement, IntoElement, ListSizingBehavior, ParentElement,
    Pixels, SharedString, Styled, component::ActiveTheme, div, px, relative, uniform_list,
};

use super::{
    label,
    theme::{ROW_HEIGHT, SPACE_MD, SPACE_SM, TextRole},
};

const TRAILING_COLUMN_WIDTH: Pixels = px(128.);

pub(crate) fn two_column_table(
    id: impl Into<ElementId>,
    headings: [&'static str; 2],
    row_count: usize,
    cells: impl Fn(usize) -> (SharedString, SharedString) + 'static,
    cx: &App,
) -> impl IntoElement {
    div()
        .flex()
        .flex_col()
        .flex_1()
        .min_h_0()
        .child(table_line(headings[0], headings[1], TextRole::Heading, cx))
        .child(
            uniform_list(id, row_count, move |range, _, cx| {
                range
                    .map(|index| {
                        let (leading, trailing) = cells(index);
                        table_line(leading, trailing, TextRole::Body, cx).id(index)
                    })
                    .collect()
            })
            .with_sizing_behavior(ListSizingBehavior::Auto)
            .w_full()
            .min_h_0()
            .flex_1(),
        )
}

fn table_line(
    leading: impl Into<SharedString>,
    trailing: impl Into<SharedString>,
    role: TextRole,
    cx: &App,
) -> Div {
    div()
        .w_full()
        .h(ROW_HEIGHT)
        .flex_shrink_0()
        .flex()
        .items_center()
        .gap(SPACE_MD)
        .px(SPACE_SM)
        .border_b_1()
        .border_color(cx.theme().border)
        .child(label(leading, role, cx).flex_1().min_w_0().truncate())
        .child(
            label(trailing, role, cx)
                .w(TRAILING_COLUMN_WIDTH)
                .max_w(relative(0.5))
                .flex_shrink_0()
                .truncate()
                .text_right(),
        )
}
