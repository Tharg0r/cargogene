//! Shared styles and components for desktop views.
//!
//! Views supply content and actions. Define type, spacing, and states here.

mod table;
mod theme;

use gpui::{
    App, ClickEvent, Div, ElementId, InteractiveElement, IntoElement, ParentElement, SharedString,
    StatefulInteractiveElement, Styled, Window,
    component::{
        ActiveTheme, Selectable,
        button::{Button, ButtonVariants},
        label::Label,
    },
    div, px,
};
use theme::{ROW_HEIGHT, SPACE_LG, SPACE_MD, SPACE_SM, SPACE_XS, TextRole};

pub(crate) use table::two_column_table;

#[track_caller]
fn label(value: impl Into<SharedString>, role: TextRole, cx: &App) -> Label {
    let theme = cx.theme();
    let color = match role {
        TextRole::Heading | TextRole::Metadata => theme.muted_foreground,
        TextRole::Body | TextRole::Title => theme.foreground,
    };
    role.style(Label::new(value), theme).text_color(color)
}

pub(crate) fn surface(cx: &App) -> Div {
    let theme = cx.theme();
    TextRole::Body
        .style(div(), theme)
        .bg(theme.background)
        .text_color(theme.foreground)
}

pub(crate) fn sidebar(
    id: impl Into<ElementId>,
    title: impl Into<SharedString>,
    items: impl IntoIterator<Item = impl IntoElement>,
    cx: &App,
) -> Div {
    let theme = cx.theme();
    div()
        .flex()
        .flex_col()
        .w(px(200.))
        .flex_shrink_0()
        .pt(SPACE_MD)
        .gap(SPACE_SM)
        .border_r_1()
        .border_color(theme.sidebar_border)
        .bg(theme.sidebar)
        .child(
            div()
                .px(SPACE_LG)
                .child(label(title, TextRole::Heading, cx)),
        )
        .child(
            div()
                .id(id)
                .flex()
                .flex_col()
                .flex_1()
                .min_h_0()
                .overflow_y_scroll()
                .px(SPACE_SM)
                .pb(SPACE_SM)
                .gap(SPACE_XS)
                .children(items),
        )
}

pub(crate) fn sidebar_row(
    id: impl Into<ElementId>,
    title: impl Into<SharedString>,
    selected: bool,
    on_click: impl Fn(&ClickEvent, &mut Window, &mut App) + 'static,
    cx: &App,
) -> impl IntoElement {
    let title = title.into();
    Button::new(id)
        .ghost()
        .selected(selected)
        .w_full()
        .h(ROW_HEIGHT)
        .px(SPACE_SM)
        .accessibility_label(title.clone())
        .child(
            TextRole::Body
                .style(div(), cx.theme())
                .w_full()
                .min_w_0()
                .truncate()
                .child(title),
        )
        .on_click(on_click)
}

pub(crate) fn document_pane(
    title: impl Into<SharedString>,
    metadata: impl Into<SharedString>,
    content: impl IntoElement,

    cx: &App,
) -> Div {
    div()
        .flex()
        .flex_col()
        .flex_1()
        .min_w_0()
        .min_h_0()
        .px(SPACE_LG)
        .pt(SPACE_LG)
        .child(
            div()
                .flex()
                .flex_col()
                .gap(SPACE_XS)
                .pb(SPACE_MD)
                .child(label(title, TextRole::Title, cx).truncate())
                .child(label(metadata, TextRole::Metadata, cx)),
        )
        .child(content)
}

pub(crate) fn bottom_bar(path: Option<SharedString>, cx: &App) -> Div {
    div()
        .flex()
        .flex_shrink_0()
        .items_center()
        .h(ROW_HEIGHT)
        .px(SPACE_MD)
        .gap(SPACE_SM)
        .border_t_1()
        .border_color(cx.theme().border)
        .child(
            label(path.unwrap_or_default(), TextRole::Metadata, cx)
                .flex_1()
                .min_w_0()
                .truncate()
                .text_ellipsis_middle(),
        )
}

pub(crate) fn status_bar(message: impl Into<SharedString>, cx: &App) -> Div {
    div()
        .flex()
        .items_center()
        .px(SPACE_MD)
        .py(SPACE_XS)
        .gap(SPACE_SM)
        .border_b_1()
        .border_color(cx.theme().border)
        .child(label(message, TextRole::Body, cx).flex_1().min_w_0())
}

pub(crate) fn action_button(
    id: impl Into<ElementId>,
    title: impl Into<SharedString>,
    on_click: impl Fn(&ClickEvent, &mut Window, &mut App) + 'static,
    cx: &App,
) -> impl IntoElement {
    let title = title.into();
    Button::new(id)
        .h(ROW_HEIGHT)
        .px(SPACE_MD)
        .accessibility_label(title.clone())
        .child(TextRole::Body.style(div(), cx.theme()).child(title))
        .on_click(on_click)
}

pub(crate) fn tab_button(
    id: impl Into<ElementId>,
    title: impl Into<SharedString>,
    selected: bool,
    on_click: impl Fn(&ClickEvent, &mut Window, &mut App) + 'static,
    cx: &App,
) -> impl IntoElement {
    let title = title.into();
    Button::new(id)
        .ghost()
        .selected(selected)
        .h(ROW_HEIGHT)
        .px(SPACE_MD)
        .accessibility_label(title.clone())
        .child(TextRole::Heading.style(div(), cx.theme()).child(title))
        .on_click(on_click)
}
