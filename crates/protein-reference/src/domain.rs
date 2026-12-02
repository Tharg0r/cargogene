use crate::{Error, Feature, FeatureGeometry, FeatureOverlay, ProteinRecord as ReferenceRecord};
use cargogene_protein::{
    FeatureKind, FeatureLocation, ProteinFeature, ProteinRecord, ProteinSequence, ResidueIndex,
    ResidueRange, SequenceError, SourceReference,
};

pub fn as_protein(record: &ReferenceRecord) -> Result<ProteinRecord, SequenceError> {
    let sequence = ProteinSequence::new(record.sequence.clone())?;
    let mut protein = ProteinRecord::new(&record.name, sequence);
    protein.accession = Some(record.accession.clone());
    protein.description = record.organism.clone();
    protein.source = Some(source(record));
    protein.features = annotation_features(record);
    Ok(protein)
}

pub fn annotation_features(record: &ReferenceRecord) -> Vec<ProteinFeature> {
    let source = source(record);
    let coordinates_match = record.sequence.iter().all(u8::is_ascii_alphabetic);
    record
        .features
        .iter()
        .map(|feature| {
            annotation_feature(feature, &source, record.sequence.len(), coordinates_match)
        })
        .collect()
}

pub fn interpro_overlay_features(
    record: &ReferenceRecord,
    overlay: &FeatureOverlay,
) -> Result<Vec<ProteinFeature>, Error> {
    if !overlay.matches_sequence(&record.sequence) {
        return Err(Error::Data(
            "The InterPro sequence does not match the selected protein.",
        ));
    }
    let source = SourceReference {
        database: "InterPro".to_owned(),
        accession: record.accession.clone(),
        release: None,
        url: None,
    };
    let coordinates_match = record.sequence.iter().all(u8::is_ascii_alphabetic);
    Ok(overlay
        .features
        .iter()
        .map(|feature| {
            annotation_feature(feature, &source, record.sequence.len(), coordinates_match)
        })
        .collect())
}

fn annotation_feature(
    item: &Feature,
    source: &SourceReference,
    length: usize,
    coordinates_match: bool,
) -> ProteinFeature {
    let location = if coordinates_match {
        feature_location(item, length)
    } else {
        None
    }
    .unwrap_or_else(|| {
        FeatureLocation::Unmapped(format!(
            "{}–{} (source coordinates)",
            item.range.start.saturating_add(1),
            item.range.end,
        ))
    });
    let label = if item.description.is_empty() {
        item.id.as_deref().unwrap_or(&item.kind)
    } else {
        &item.description
    };
    let mut feature = ProteinFeature::new(feature_kind(&item.kind), label, location);
    let mut details = item.details.clone();
    if let Some(id) = &item.id
        && id != label
    {
        details.push(("Identifier".to_owned(), id.clone()));
    }
    if let Some(provider) = &item.source
        && provider != &source.database
    {
        details.push(("Source".to_owned(), provider.clone()));
    }
    if !details.is_empty() {
        feature.description = Some(
            details
                .iter()
                .map(|(key, value)| format!("{key} · {value}"))
                .collect::<Vec<_>>()
                .join("\n"),
        );
    }
    feature.evidence.clone_from(&item.evidence);
    let mut source = source.clone();
    if let Some(provenance) = &item.provenance {
        source.url = Some(provenance.url.clone());
        source.release = provenance.release.clone().or(source.release);
    }
    feature.source = Some(source);
    feature
}

fn feature_location(item: &Feature, length: usize) -> Option<FeatureLocation> {
    let range = ResidueRange::new(item.range.start, item.range.end)?;
    if range.end() > length {
        return None;
    }
    Some(match &item.geometry {
        FeatureGeometry::Span => FeatureLocation::Span(range),
        FeatureGeometry::Site if range.len() == 1 => FeatureLocation::Site(range.start()),
        FeatureGeometry::Site => return None,
        FeatureGeometry::Bond => {
            FeatureLocation::Bond(range.start(), ResidueIndex::new(range.end() - 1))
        }
        FeatureGeometry::Segments(segments) => {
            let segments: Vec<_> = segments
                .iter()
                .map(|segment| {
                    if segment.start < item.range.start || segment.end > item.range.end {
                        return None;
                    }
                    ResidueRange::new(segment.start, segment.end)
                })
                .collect::<Option<_>>()?;
            if segments.is_empty() {
                return None;
            }
            FeatureLocation::Segments(segments)
        }
    })
}

fn source(record: &ReferenceRecord) -> SourceReference {
    SourceReference {
        database: record.database.name().to_owned(),
        accession: record.accession.clone(),
        release: record
            .provenance
            .release
            .clone()
            .or_else(|| record.version.clone()),
        url: Some(record.provenance.url.clone()),
    }
}

fn feature_kind(value: &str) -> FeatureKind {
    match value.to_ascii_lowercase().as_str() {
        "domain" | "protein domain" => FeatureKind::Domain,
        "family" => FeatureKind::Family,
        "repeat" => FeatureKind::Repeat,
        "motif" => FeatureKind::Motif,
        "active site" => FeatureKind::ActiveSite,
        "binding site" => FeatureKind::BindingSite,
        "metal binding" => FeatureKind::MetalBinding,
        "modified residue" | "lipidation" | "glycosylation" => FeatureKind::Modification,
        "disulfide bond" => FeatureKind::DisulfideBond,
        "cross-link" => FeatureKind::CrossLink,
        "signal" | "transit peptide" | "propeptide" => FeatureKind::Cleavage,
        "chain" | "peptide" => FeatureKind::Chain,
        "transmembrane" | "intramembrane" => FeatureKind::Transmembrane,
        "disordered" | "disorder" => FeatureKind::Disorder,
        "compositional bias" | "low complexity" => FeatureKind::LowComplexity,
        "helix" | "turn" | "strand" => FeatureKind::SecondaryStructure,
        "natural variant" | "variant" => FeatureKind::Variant,
        "exon" | "split codon" => FeatureKind::Exon,
        _ => FeatureKind::Other(value.to_owned()),
    }
}
