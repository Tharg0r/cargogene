mod pdf;

use cargogene_protein::{
    FeatureGroup, FeatureLocation, ProteinFeature, ProteinRecord, ResidueAxis, ResidueIndex,
    ResidueRange,
};
use std::io::{self, Write};

const WIDTH: f64 = 960.0;
const START_X: f64 = 130.0;
const END_X: f64 = WIDTH - 32.0;
const RULER_Y: f64 = 84.0;
const TRACK_H: f64 = 26.0;
const MAX_TRACK_ROWS: usize = 6;
const MAX_TRACK_MARKS: usize = 400;
const DENSITY_BINS: usize = 96;
const INK: &str = "#17262b";
const MUTED: &str = "#445960";
const RULE: &str = "#cedadd";

pub fn write_feature_csv(record: &ProteinRecord, output: &mut impl Write) -> io::Result<()> {
    output.write_all(
        b"protein,accession,type,name,location_type,location_1_based,description,evidence,source,source_accession,release,url,stale\r\n",
    )?;
    let parent = record.fragment.as_ref();
    let source = record
        .source
        .as_ref()
        .or_else(|| parent.and_then(|parent| parent.original_source.as_ref()));
    let accession = record
        .accession
        .as_deref()
        .or_else(|| parent.and_then(|parent| parent.original_accession.as_deref()));
    if source.is_some() || accession.is_some() || parent.is_some() {
        let parent_range = parent
            .map(|parent| csv_range(parent.parent_range))
            .unwrap_or_default();
        let parent_name = parent
            .map(|parent| parent.parent_name.as_str())
            .unwrap_or_default();
        let description = match parent {
            Some(parent) => format!(
                "{} · {} outside · {} partial · {} unmapped · {} stale",
                record.description.as_deref().unwrap_or_default(),
                parent.omitted.outside,
                parent.omitted.partial,
                parent.omitted.unmapped,
                parent.omitted.stale,
            ),
            None => record.description.clone().unwrap_or_default(),
        };
        write_csv_row(
            output,
            &[
                &record.name,
                record.accession.as_deref().unwrap_or_default(),
                "Protein record",
                parent_name,
                if parent.is_some() { "parent_range" } else { "" },
                &parent_range,
                &description,
                "",
                source.map_or("", |source| source.database.as_str()),
                source
                    .map(|source| source.accession.as_str())
                    .or(accession)
                    .unwrap_or_default(),
                source
                    .and_then(|source| source.release.as_deref())
                    .unwrap_or_default(),
                source
                    .and_then(|source| source.url.as_deref())
                    .unwrap_or_default(),
                "",
            ],
        )?;
    }
    for feature in &record.features {
        let (location_type, location) = location_parts(&feature.location);
        let source = feature.source.as_ref();
        write_csv_row(
            output,
            &[
                &record.name,
                record.accession.as_deref().unwrap_or_default(),
                feature.kind.name(),
                &feature.label,
                location_type,
                &location,
                feature.description.as_deref().unwrap_or_default(),
                &feature.evidence.join(" | "),
                source.map_or("", |source| source.database.as_str()),
                source.map_or("", |source| source.accession.as_str()),
                source
                    .and_then(|source| source.release.as_deref())
                    .unwrap_or_default(),
                source
                    .and_then(|source| source.url.as_deref())
                    .unwrap_or_default(),
                if feature.stale { "true" } else { "false" },
            ],
        )?;
    }
    Ok(())
}

pub fn write_feature_svg(record: &ProteinRecord, output: &mut impl Write) -> io::Result<()> {
    FeatureMap::new(record).write(output)
}

pub fn write_feature_pdf(record: &ProteinRecord, output: &mut impl Write) -> io::Result<()> {
    let mut svg = Vec::new();
    write_feature_svg(record, &mut svg)?;
    let document = pdf::from_svg(&svg, &record.name)?;
    output.write_all(&document)
}

fn location_parts(location: &FeatureLocation) -> (&'static str, String) {
    match location {
        FeatureLocation::Span(range) => ("span", csv_range(*range)),
        FeatureLocation::Site(index) => ("site", index.one_based().to_string()),
        FeatureLocation::Bond(a, b) => ("bond", format!("{};{}", a.one_based(), b.one_based())),
        FeatureLocation::Segments(ranges) => (
            "segments",
            ranges
                .iter()
                .copied()
                .map(csv_range)
                .collect::<Vec<_>>()
                .join(";"),
        ),
        FeatureLocation::Unmapped(value) => ("unmapped", value.clone()),
    }
}

fn csv_range(range: ResidueRange) -> String {
    format!("{}..{}", range.start().one_based(), range.end())
}

fn write_csv_row(output: &mut impl Write, fields: &[&str]) -> io::Result<()> {
    for (index, field) in fields.iter().enumerate() {
        if index != 0 {
            output.write_all(b",")?;
        }
        output.write_all(b"\"")?;
        for (index, part) in field.split('"').enumerate() {
            if index != 0 {
                output.write_all(b"\"\"")?;
            }
            output.write_all(part.as_bytes())?;
        }
        output.write_all(b"\"")?;
    }
    output.write_all(b"\r\n")
}

struct FeatureMap<'a> {
    protein: &'a ProteinRecord,
    axis: Option<ResidueAxis>,
    tracks: Vec<(FeatureGroup, Track<'a>)>,
    omitted: usize,
}

enum Track<'a> {
    Detail(Vec<Vec<Mark<'a>>>),
    Density {
        bins: Box<[usize; DENSITY_BINS]>,
        count: usize,
    },
}

#[derive(Default)]
struct TrackBuilder<'a> {
    marks: Vec<Mark<'a>>,
    bins: Option<Box<[usize; DENSITY_BINS]>>,
    count: usize,
}

#[derive(Clone)]
struct Mark<'a> {
    feature: &'a ProteinFeature,
    range: ResidueRange,
    start: f64,
    end: f64,
    caption: String,
}

impl<'a> FeatureMap<'a> {
    fn new(protein: &'a ProteinRecord) -> Self {
        let axis = ResidueAxis::new(protein.sequence.len());
        let mut omitted = 0;
        let mut by_group: [TrackBuilder<'a>; FeatureGroup::ALL.len()] =
            std::array::from_fn(|_| TrackBuilder::default());
        let tracks = if let Some(axis) = axis {
            for feature in &protein.features {
                if let Some(range) = feature
                    .location
                    .bounds()
                    .filter(|range| range.end() <= axis.residue_count())
                    && !feature.stale
                {
                    by_group[feature.kind.group() as usize].add(feature, range, axis);
                } else {
                    omitted += 1;
                }
            }
            FeatureGroup::ALL
                .into_iter()
                .zip(by_group)
                .filter(|(_, builder)| builder.count != 0)
                .map(|(group, builder)| (group, builder.finish(axis.residue_count())))
                .collect()
        } else {
            omitted = protein.features.len();
            Vec::new()
        };
        Self {
            protein,
            axis,
            tracks,
            omitted,
        }
    }

    fn write(&self, out: &mut impl Write) -> io::Result<()> {
        let tracks_h = self
            .tracks
            .iter()
            .map(|(_, track)| track.height())
            .sum::<f64>();
        let caption_y = RULER_Y + 41.0 + tracks_h;
        let height = caption_y + 28.0;
        writeln!(
            out,
            r#"<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height}" viewBox="0 0 {WIDTH} {height}" role="img" aria-labelledby="figure-title figure-desc">"#,
        )?;
        let length = self.protein.sequence.len();
        let title = escape(&self.protein.name);
        let description = format!(
            "Protein feature map for {title}. {} residues. Positions start at one.",
            length
        );
        writeln!(
            out,
            r#"<title id="figure-title">{title}</title><desc id="figure-desc">{description}</desc>"#
        )?;
        rect(out, 0.0, 0.0, WIDTH, height, "#ffffff")?;
        text(
            out,
            32.0,
            38.0,
            20,
            INK,
            "start",
            &shorten(&self.protein.name, 54),
        )?;
        let mut metadata = format!("{length} aa");
        if let Some(accession) = &self.protein.accession {
            metadata.push_str("  ·  ");
            metadata.push_str(&shorten(accession, 56));
        }
        text(out, 32.0, 58.0, 12, MUTED, "start", &metadata)?;
        if let Some(axis) = self.axis {
            self.write_ruler(axis, out)?;
            let mut y = RULER_Y + 22.0;
            for (group, track) in &self.tracks {
                track.write(*group, y, axis, out)?;
                y += track.height();
            }
        }
        let mut caption = if self.tracks.is_empty() {
            String::from("No mapped features")
        } else {
            String::from("Positions start at one")
        };
        if self
            .tracks
            .iter()
            .any(|(_, track)| matches!(track, Track::Density { .. }))
        {
            caption.push_str("  ·  Dense tracks show counts by region");
        }
        if self.omitted > 0 {
            caption.push_str(&format!("  ·  {} unmapped or stale", self.omitted));
        }
        text(out, 32.0, caption_y, 11, MUTED, "start", &caption)?;
        writeln!(out, "</svg>")
    }

    fn write_ruler(&self, axis: ResidueAxis, out: &mut impl Write) -> io::Result<()> {
        rect(out, START_X, RULER_Y, END_X - START_X, 1.0, INK)?;
        let length = axis.residue_count();
        let mut ticks = vec![1];
        let step = tick_step((length - 1) / 5);
        let end = length.saturating_sub(step / 2);
        ticks.extend(
            (step..end)
                .step_by(step)
                .filter(|position| *position > step / 2 + 1),
        );
        if length > 1 {
            ticks.push(length);
        }
        for tick in ticks {
            let x = plot(axis.center(ResidueIndex::new(tick - 1)));
            rect(out, x - 0.5, RULER_Y, 1.0, 4.0, INK)?;
            text(
                out,
                x,
                RULER_Y - 9.0,
                11,
                MUTED,
                "middle",
                &tick.to_string(),
            )?;
        }
        Ok(())
    }
}

impl<'a> TrackBuilder<'a> {
    fn add(&mut self, feature: &'a ProteinFeature, range: ResidueRange, axis: ResidueAxis) {
        let length = axis.residue_count();
        self.count += 1;
        if let Some(bins) = &mut self.bins {
            feature.location.count_bins(length, bins);
            return;
        }
        if self.marks.len() == MAX_TRACK_MARKS {
            let mut bins = Box::new([0; DENSITY_BINS]);
            for mark in self.marks.drain(..) {
                mark.feature.location.count_bins(length, &mut bins);
            }
            feature.location.count_bins(length, &mut bins);
            self.bins = Some(bins);
            return;
        }
        self.marks.push(Mark {
            feature,
            range,
            start: plot(axis.edge(range.start().offset())),
            end: plot(axis.edge(range.end())),
            caption: shorten(&feature.label, 24),
        });
    }

    fn finish(self, length: usize) -> Track<'a> {
        if let Some(bins) = self.bins {
            Track::Density {
                bins,
                count: self.count,
            }
        } else {
            Track::new(self.marks, length)
        }
    }
}

impl<'a> Track<'a> {
    fn new(mut marks: Vec<Mark<'a>>, length: usize) -> Self {
        marks.sort_by_key(|mark| mark.range);
        let mut rows: Vec<Vec<Mark<'a>>> = Vec::new();
        let mut ends: Vec<f64> = Vec::new();
        for mark in &marks {
            let caption_end = (mark.start + (mark.caption.chars().count() as f64 * 7.0)).min(END_X);
            let end = mark.end.max(caption_end) + 10.0;
            if let Some(index) = ends.iter().position(|occupied| *occupied < mark.start) {
                ends[index] = end;
                rows[index].push(mark.clone());
            } else if rows.len() < MAX_TRACK_ROWS {
                ends.push(end);
                rows.push(vec![mark.clone()]);
            } else {
                return Self::density(&marks, length);
            }
        }
        Self::Detail(rows)
    }

    fn density(marks: &[Mark<'_>], length: usize) -> Self {
        let mut counts = Box::new([0usize; DENSITY_BINS]);
        for mark in marks {
            mark.feature.location.count_bins(length, &mut counts);
        }
        Self::Density {
            bins: counts,
            count: marks.len(),
        }
    }

    fn height(&self) -> f64 {
        match self {
            Self::Detail(rows) => rows.len() as f64 * TRACK_H + 8.0,
            Self::Density { .. } => TRACK_H + 8.0,
        }
    }

    fn write(
        &self,
        group: FeatureGroup,
        y: f64,
        axis: ResidueAxis,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let color = match group {
            FeatureGroup::Domains => "#186872",
            FeatureGroup::Sites => "#9a571c",
            FeatureGroup::Processing => "#5c5186",
            FeatureGroup::Regions => "#246944",
            FeatureGroup::Variants => "#a23f52",
            FeatureGroup::Exons => "#56636b",
        };
        writeln!(out, "<g><title>{}</title>", group.label())?;
        text(out, 32.0, y + 9.0, 12, INK, "start", group.label())?;
        match self {
            Self::Detail(rows) => {
                for (index, marks) in rows.iter().enumerate() {
                    let center = y + 6.0 + index as f64 * TRACK_H;
                    rect(out, START_X, center, END_X - START_X, 1.0, RULE)?;
                    for mark in marks {
                        mark.write(center, axis, color, out)?;
                    }
                }
            }
            Self::Density { bins, count } => {
                let label = format!("{count} features");
                text(out, START_X, y + 23.0, 10, MUTED, "start", &label)?;
                let bars = bins
                    .iter()
                    .copied()
                    .enumerate()
                    .filter_map(|(index, count)| {
                        if count == 0 {
                            return None;
                        }
                        axis.bin_cells(index, DENSITY_BINS)
                            .map(|cells| (axis.span(cells), count))
                    });
                let maximum = bars.clone().map(|(_, count)| count).max().unwrap_or(1);
                for (edges, count) in bars {
                    let height = 3.0 + 12.0 * count as f64 / maximum as f64;
                    let start = plot(edges.start);
                    let width = plot(edges.end) - start;
                    let inset = (width / 4.0).min(0.25);
                    rect(
                        out,
                        start + inset,
                        y + 10.0 - height,
                        width - 2.0 * inset,
                        height,
                        color,
                    )?;
                }
            }
        }
        writeln!(out, "</g>")
    }
}

impl Mark<'_> {
    fn write(
        &self,
        center: f64,
        axis: ResidueAxis,
        color: &str,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let details = format!(
            "{} · {} · {}",
            self.feature.kind.name(),
            self.feature.label,
            self.feature.location
        );
        writeln!(out, "<g><title>{}</title>", escape(&details))?;
        let site = |out: &mut _, residue| {
            let x = plot(axis.center(residue));
            rect(out, x - 1.0, center - 6.0, 2.0, 13.0, color)
        };
        let span = |out: &mut _, range: ResidueRange| {
            let edges = axis.span(range);
            let start = plot(edges.start);
            rect(
                out,
                start,
                center - 4.0,
                plot(edges.end) - start,
                9.0,
                color,
            )
        };
        match &self.feature.location {
            FeatureLocation::Span(range) => span(out, *range)?,
            FeatureLocation::Site(index) => site(out, *index)?,
            FeatureLocation::Bond(a, b) => {
                let start = plot(axis.center((*a).min(*b)));
                let end = plot(axis.center((*a).max(*b)));
                rect(out, start, center, end - start, 1.0, color)?;
                site(out, *a)?;
                site(out, *b)?;
            }
            FeatureLocation::Segments(ranges) => {
                rect(out, self.start, center, self.end - self.start, 1.0, color)?;
                for range in ranges {
                    span(out, *range)?;
                }
            }
            FeatureLocation::Unmapped(_) => {}
        }
        let label_x = match &self.feature.location {
            FeatureLocation::Site(residue) => plot(axis.center(*residue)),
            FeatureLocation::Bond(a, b) => plot(axis.center((*a).min(*b))),
            _ => self.start,
        };
        let allowed_chars = ((END_X - label_x) / 7.0) as usize;
        if allowed_chars >= 3 && !self.caption.is_empty() {
            text(
                out,
                label_x,
                center + 16.0,
                10,
                MUTED,
                "start",
                &shorten(&self.caption, allowed_chars),
            )?;
        }
        writeln!(out, "</g>")
    }
}

fn plot(position: f64) -> f64 {
    START_X + (END_X - START_X) * position
}

fn tick_step(raw: usize) -> usize {
    if raw < 10 {
        return raw.max(1);
    }
    let power = 10usize.pow(raw.ilog10());
    match raw / power {
        1 => power,
        2..=4 => 2 * power,
        _ => 5 * power,
    }
}

fn shorten(text: &str, maximum: usize) -> String {
    let mut chars = text.chars();
    let prefix = chars
        .by_ref()
        .take(maximum.saturating_sub(1))
        .collect::<String>();
    match (chars.next(), chars.next()) {
        (Some(last), None) => prefix + &last.to_string(),
        (Some(_), Some(_)) => prefix + "…",
        _ => prefix,
    }
}

fn escape(text: &str) -> String {
    let mut escaped = String::new();
    for ch in text.chars() {
        match ch {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '\t' | '\r' | '\n' => escaped.push(' '),
            '\u{0}'..='\u{1f}' | '\u{fffe}' | '\u{ffff}' => escaped.push('�'),
            _ => escaped.push(ch),
        }
    }
    escaped
}

fn rect(out: &mut impl Write, x: f64, y: f64, w: f64, h: f64, color: &str) -> io::Result<()> {
    writeln!(
        out,
        r#"<rect x="{x:.5}" y="{y:.2}" width="{w:.5}" height="{h:.2}" fill="{color}"/>"#
    )
}

fn text(
    out: &mut impl Write,
    x: f64,
    y: f64,
    size: usize,
    color: &str,
    anchor: &str,
    value: &str,
) -> io::Result<()> {
    let text = escape(value);
    writeln!(
        out,
        r#"<text x="{x:.5}" y="{y:.2}" fill="{color}" font-family="Arial, Helvetica, DejaVu Sans, sans-serif" font-size="{size}" text-anchor="{anchor}">{text}</text>"#,
    )
}

#[cfg(test)]
mod tests {
    use cargogene_protein::{FeatureKind, ProteinSequence};

    use super::*;

    #[test]
    fn ruler_sites_and_spans_align_on_residue_cells() {
        let mut record = ProteinRecord::new("Fixture", ProteinSequence::new(*b"A-C?").unwrap());
        record.features.push(ProteinFeature::new(
            FeatureKind::Domain,
            "Span",
            FeatureLocation::Span(ResidueRange::from_one_based(2, 3).unwrap()),
        ));
        record.features.push(ProteinFeature::new(
            FeatureKind::Motif,
            "Last site",
            FeatureLocation::Site(ResidueIndex::new(2)),
        ));
        record.features.push(ProteinFeature::new(
            FeatureKind::DisulfideBond,
            "Bond",
            FeatureLocation::Bond(ResidueIndex::new(0), ResidueIndex::new(2)),
        ));
        let mut bytes = Vec::new();
        write_feature_svg(&record, &mut bytes).unwrap();
        let svg = String::from_utf8(bytes).unwrap();
        assert!(svg.contains(r#"<text x="795.00000" y="75.00""#));
        assert!(svg.contains(r#"<rect x="794.50000" y="84.00" width="1.00000""#));
        assert!(svg.contains(r#"<rect x="794.00000" y="166.00" width="2.00000""#));
        assert!(svg.contains(r#"<rect x="396.00000" y="108.00" width="532.00000""#));
        assert!(svg.lines().any(|line| {
            line.starts_with(r#"<rect x="263.00000""#)
                && line.contains(r##"width="532.00000" height="1.00" fill="#9a571c""##)
        }));
    }

    #[test]
    fn one_residue_density_uses_its_cell_and_empty_figures_omit_the_axis() {
        let record =
            |symbols: &[u8]| ProteinRecord::new("Fixture", ProteinSequence::new(symbols).unwrap());
        let mut single = record(b"A");
        for index in 0..MAX_TRACK_ROWS + 1 {
            single.features.push(ProteinFeature::new(
                FeatureKind::Motif,
                format!("Site {index}"),
                FeatureLocation::Site(ResidueIndex::new(0)),
            ));
        }
        let mut bytes = Vec::new();
        write_feature_svg(&single, &mut bytes).unwrap();
        let svg = String::from_utf8(bytes).unwrap();
        assert!(svg.contains(r#"<text x="529.00000" y="75.00""#));
        assert!(svg.lines().any(|line| {
            line.starts_with(r#"<rect x="130.25000""#)
                && line.contains(r##"width="797.50000" height="15.00" fill="#9a571c""##)
        }));

        let mut bytes = Vec::new();
        write_feature_svg(&record(b"---"), &mut bytes).unwrap();
        let svg = String::from_utf8(bytes).unwrap();
        assert!(!svg.contains(r#"y="84.00""#));
        assert!(svg.contains("No mapped features"));
    }

    #[test]
    fn feature_table_keeps_compound_and_unmapped_positions() {
        let mut record =
            ProteinRecord::new("Fixture", ProteinSequence::new(*b"ACDEFGHIK").unwrap());
        record.features.push(ProteinFeature::new(
            FeatureKind::Motif,
            "Name, with \"quotes\"",
            FeatureLocation::Segments(vec![
                ResidueRange::from_one_based(1, 2).unwrap(),
                ResidueRange::from_one_based(5, 6).unwrap(),
            ]),
        ));
        record.features.push(ProteinFeature::new(
            FeatureKind::Motif,
            "Unknown position",
            FeatureLocation::Unmapped("join(<5..9,12..>15)".into()),
        ));
        let mut bytes = Vec::new();
        write_feature_csv(&record, &mut bytes).unwrap();
        let csv = String::from_utf8(bytes).unwrap();
        assert!(csv.contains("\"Name, with \"\"quotes\"\"\",\"segments\",\"1..2;5..6\""));
        assert!(csv.contains("\"unmapped\",\"join(<5..9,12..>15)\""));
    }

    #[test]
    fn feature_map_escapes_text_and_omits_stale_locations() {
        let mut record =
            ProteinRecord::new("Name <A> & <B>", ProteinSequence::new(*b"ACDEFG").unwrap());
        let target = FeatureLocation::Span(ResidueRange::from_one_based(1, 2).unwrap());
        record.features.push(ProteinFeature::new(
            FeatureKind::Domain,
            "Mapped <region>",
            target.clone(),
        ));
        let mut stale = ProteinFeature::new(FeatureKind::Domain, "Stale feature", target);
        stale.stale = true;
        record.features.push(stale);
        let mut bytes = Vec::new();
        write_feature_svg(&record, &mut bytes).unwrap();
        let svg = String::from_utf8(bytes).unwrap();
        assert!(svg.contains("Name &lt;A&gt; &amp; &lt;B&gt;"));
        assert!(svg.contains("Mapped &lt;region&gt;"));
        assert!(!svg.contains("Stale feature"));
        assert!(svg.contains("1 unmapped or stale"));
    }

    #[test]
    fn dense_figures_include_a_feature_count() {
        let mut record = ProteinRecord::new("Fixture", ProteinSequence::new(*b"ACDEFG").unwrap());
        let target = FeatureLocation::Span(ResidueRange::from_one_based(1, 2).unwrap());
        for index in 0..MAX_TRACK_ROWS + 1 {
            record.features.push(ProteinFeature::new(
                FeatureKind::Domain,
                format!("Overlapping feature {index}"),
                target.clone(),
            ));
        }
        let mut bytes = Vec::new();
        write_feature_svg(&record, &mut bytes).unwrap();
        let svg = String::from_utf8(bytes).unwrap();
        assert!(svg.contains("7 features"));
        assert!(svg.contains("Dense tracks show counts by region"));
    }
}
