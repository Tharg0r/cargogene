use std::{
    io,
    sync::{Arc, OnceLock},
};

use pdf_writer::{Content, Name, Pdf, Rect, Ref, Str, TextStr, types::TextRenderingMode};
use usvg::{
    FillRule, Group, Node, Paint, Path,
    tiny_skia_path::{PathSegment, Point},
};

const TEXT_FONT: Name = Name(b"FigureText");

pub(super) fn from_svg(svg: &[u8], title: &str) -> io::Result<Vec<u8>> {
    let fontdb = font_database();
    if fontdb.faces().next().is_none() {
        return Err(io::Error::other(
            "Install a system font to export a PDF figure.",
        ));
    }
    let options = usvg::Options {
        fontdb,
        ..Default::default()
    };
    let tree = usvg::Tree::from_data(svg, &options).map_err(io::Error::other)?;
    let width = tree.size().width();
    let height = tree.size().height();
    let mut content = Content::new();
    content.transform([1.0, 0.0, 0.0, -1.0, 0.0, height]);
    render_group(tree.root(), &mut content)?;

    let catalog = Ref::new(1);
    let pages = Ref::new(2);
    let page = Ref::new(3);
    let contents = Ref::new(4);
    let font = Ref::new(5);
    let metadata = Ref::new(6);
    let mut pdf = Pdf::new();
    pdf.catalog(catalog).pages(pages);
    pdf.pages(pages).kids([page]).count(1);
    pdf.page(page)
        .parent(pages)
        .media_box(Rect::new(0.0, 0.0, width, height))
        .contents(contents)
        .resources()
        .fonts()
        .pair(TEXT_FONT, font);
    pdf.type1_font(font).base_font(Name(b"Courier"));
    pdf.document_info(metadata).title(TextStr(title));
    pdf.stream(contents, &content.finish());
    Ok(pdf.finish())
}

fn font_database() -> Arc<usvg::fontdb::Database> {
    static FONTS: OnceLock<Arc<usvg::fontdb::Database>> = OnceLock::new();
    FONTS
        .get_or_init(|| {
            let mut fonts = usvg::fontdb::Database::new();
            fonts.load_system_fonts();
            Arc::new(fonts)
        })
        .clone()
}

fn render_group(group: &Group, content: &mut Content) -> io::Result<()> {
    for node in group.children() {
        match node {
            Node::Group(group) => render_group(group, content)?,
            Node::Path(path) if path.is_visible() => render_path(path, content)?,
            Node::Path(_) => {}
            Node::Text(text) => render_text(text, content)?,
            Node::Image(_) => return Err(io::Error::other("The feature map contains an image.")),
        }
    }
    Ok(())
}

fn render_text(text: &usvg::Text, content: &mut Content) -> io::Result<()> {
    render_group(text.flattened(), content)?;
    let label: String = text.chunks().iter().map(|chunk| chunk.text()).collect();
    let bounds = text.abs_bounding_box();
    if !label.is_empty() && bounds.width() > 0.0 && bounds.height() > 0.0 {
        // Keep the label selectable where its vector outlines are drawn.
        content
            .begin_marked_content_with_properties(Name(b"Span"))
            .properties()
            .actual_text(TextStr(&label));
        content
            .begin_text()
            .set_font(TEXT_FONT, 1.0)
            .set_text_rendering_mode(TextRenderingMode::Invisible)
            .set_text_matrix([
                bounds.width() / 0.6,
                0.0,
                0.0,
                -bounds.height(),
                bounds.left(),
                bounds.bottom(),
            ])
            .show(Str(b"X"))
            .end_text()
            .end_marked_content();
    }
    Ok(())
}

fn render_path(path: &Path, content: &mut Content) -> io::Result<()> {
    let Some(fill) = path.fill() else {
        return Ok(());
    };
    let Paint::Color(color) = *fill.paint() else {
        return Err(io::Error::other(
            "The feature map contains an unsupported fill.",
        ));
    };
    let transform = path.abs_transform();
    content
        .save_state()
        .transform([
            transform.sx,
            transform.ky,
            transform.kx,
            transform.sy,
            transform.tx,
            transform.ty,
        ])
        .set_fill_rgb(
            f32::from(color.red) / 255.0,
            f32::from(color.green) / 255.0,
            f32::from(color.blue) / 255.0,
        );
    let mut previous = Point::from_xy(0.0, 0.0);
    let mut subpath = previous;
    for segment in path.data().segments() {
        previous = match segment {
            PathSegment::MoveTo(point) => {
                content.move_to(point.x, point.y);
                subpath = point;
                point
            }
            PathSegment::LineTo(point) => {
                content.line_to(point.x, point.y);
                point
            }
            PathSegment::QuadTo(control, end) => {
                let first = quadratic_control(previous, control);
                let second = quadratic_control(end, control);
                content.cubic_to(first.x, first.y, second.x, second.y, end.x, end.y);
                end
            }
            PathSegment::CubicTo(first, second, end) => {
                content.cubic_to(first.x, first.y, second.x, second.y, end.x, end.y);
                end
            }
            PathSegment::Close => {
                content.close_path();
                subpath
            }
        };
    }
    match fill.rule() {
        FillRule::NonZero => content.fill_nonzero(),
        FillRule::EvenOdd => content.fill_even_odd(),
    };
    content.restore_state();
    Ok(())
}

fn quadratic_control(endpoint: Point, control: Point) -> Point {
    Point::from_xy(
        endpoint.x + (control.x - endpoint.x) * (2.0 / 3.0),
        endpoint.y + (control.y - endpoint.y) * (2.0 / 3.0),
    )
}
