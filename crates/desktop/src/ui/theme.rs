use gpui::{FontWeight, Pixels, Styled, component::Theme, px};

pub(super) const SPACE_XS: Pixels = px(4.);
pub(super) const SPACE_SM: Pixels = px(8.);
pub(super) const SPACE_MD: Pixels = px(12.);
pub(super) const SPACE_LG: Pixels = px(16.);
pub(super) const ROW_HEIGHT: Pixels = px(28.);

#[derive(Clone, Copy)]
pub(super) enum TextRole {
    Body,
    Heading,
    Metadata,
    Title,
}

impl TextRole {
    pub(super) fn style<E: Styled>(self, element: E, theme: &Theme) -> E {
        let (size, line_height) = match self {
            Self::Title => (px(16.), px(22.)),
            _ => (px(13.), px(18.)),
        };
        let weight = match self {
            Self::Title | Self::Heading => FontWeight::SEMIBOLD,
            Self::Body | Self::Metadata => FontWeight::NORMAL,
        };

        element
            .font_family(theme.font_family.clone())
            .text_size(size)
            .line_height(line_height)
            .font_weight(weight)
    }
}
