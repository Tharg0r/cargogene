//! Ensembl Compara gene trees and representative protein records.

use cargogene_import::{Node, Tree};
use serde::Deserialize;
use serde_json::Value;
use std::sync::atomic::AtomicBool;

use crate::ensembl::{ensembl_id, ensembl_species};
use crate::transport::check_cancel;
use crate::{Client, Error, Provenance, TranscriptContext};

const MAX_TREE_NODES: usize = 20_000;

#[derive(Debug)]
pub struct EnsemblGeneTree {
    pub accession: String,
    pub tree: Tree,
    pub nodes: Vec<GeneTreeNode>,
    pub selected_gene: usize,
    pub provenance: Provenance,
}

#[derive(Debug, Default)]
pub struct GeneTreeNode {
    pub parent: Option<usize>,
    pub gene: Option<String>,
    pub protein: Option<String>,
    pub taxon: Option<String>,
    pub event: Option<String>,
    pub bootstrap: Option<f64>,
    pub duplication_confidence: Option<f64>,
}

impl Client {
    pub fn ensembl_gene_tree(
        &self,
        context: &TranscriptContext,
        cancel: &AtomicBool,
    ) -> Result<EnsemblGeneTree, Error> {
        let species = ensembl_species(context)?;
        let gene = ensembl_id(
            context
                .gene_id
                .as_deref()
                .ok_or(Error::Data("This transcript has no gene identifier."))?,
        )?;
        let path = format!(
            "/genetree/member/id/{species}/{}?sequence=none",
            gene.stable
        );
        let key = format!("gene-tree:{species}:{}", gene.stable);
        self.with_ensembl_cohort(&key, context.release(), cancel, |cohort| {
            let (response, provenance): (RawTree, _) = cohort.json(&path)?;
            response.into_tree(&gene.stable, provenance, cancel)
        })
    }
}

#[derive(Deserialize)]
struct RawTree {
    id: String,
    rooted: Option<Value>,
    tree: RawNode,
}

#[derive(Deserialize)]
struct RawNode {
    id: Option<RawIdentifier>,
    branch_length: Option<f64>,
    taxonomy: Option<RawTaxonomy>,
    sequence: Option<RawSequence>,
    events: Option<RawEvents>,
    confidence: Option<RawConfidence>,
    #[serde(default)]
    children: Vec<RawNode>,
}

#[derive(Deserialize)]
struct RawIdentifier {
    accession: String,
    source: Option<String>,
}

impl RawIdentifier {
    fn ensembl(self) -> Option<String> {
        self.source
            .as_deref()
            .is_some_and(|source| source.eq_ignore_ascii_case("Ensembl"))
            .then(|| ensembl_id(&self.accession).ok())
            .flatten()
            .map(|id| id.stable)
    }
}

#[derive(Deserialize)]
struct RawTaxonomy {
    scientific_name: Option<String>,
    common_name: Option<String>,
}

#[derive(Deserialize)]
struct RawSequence {
    name: Option<String>,
    #[serde(default)]
    id: Vec<RawIdentifier>,
}

#[derive(Deserialize)]
struct RawEvents {
    #[serde(rename = "type")]
    kind: Option<String>,
}

#[derive(Deserialize)]
struct RawConfidence {
    bootstrap: Option<f64>,
    duplication_confidence_score: Option<f64>,
}

impl RawTree {
    fn into_tree(
        self,
        gene: &str,
        provenance: Provenance,
        cancel: &AtomicBool,
    ) -> Result<EnsemblGeneTree, Error> {
        let mut pending = vec![(None, self.tree)];
        let mut nodes = Vec::new();
        let mut tree_nodes = Vec::<Node>::new();
        let mut selected_gene = None;
        while let Some((parent, node)) = pending.pop() {
            check_cancel(cancel)?;
            let index = nodes.len();
            if node.children.len() > MAX_TREE_NODES - index - pending.len() - 1 {
                return Err(Error::Limit);
            }
            pending.extend(
                node.children
                    .into_iter()
                    .rev()
                    .map(|child| (Some(index), child)),
            );
            let gene_accession = node.id.and_then(RawIdentifier::ensembl);
            if gene_accession.as_deref() == Some(gene) && selected_gene.is_none() {
                selected_gene = Some(index);
            }
            let (protein, name) = node.sequence.map_or((None, None), |sequence| {
                (
                    sequence.id.into_iter().find_map(RawIdentifier::ensembl),
                    sequence.name,
                )
            });
            let taxon = node
                .taxonomy
                .and_then(|taxonomy| taxonomy.scientific_name.or(taxonomy.common_name));
            let event = node.events.and_then(|events| events.kind);
            let (bootstrap, duplication_confidence) =
                node.confidence.map_or((None, None), |confidence| {
                    (
                        confidence.bootstrap,
                        confidence.duplication_confidence_score,
                    )
                });
            let label = name
                .or_else(|| taxon.clone())
                .or_else(|| gene_accession.clone());
            tree_nodes.push(Node {
                label,
                branch_length: node.branch_length.map(|distance| distance.to_string()),
                ..Node::default()
            });
            if let Some(parent) = parent {
                tree_nodes[parent].children.push(index);
            }
            nodes.push(GeneTreeNode {
                parent,
                gene: gene_accession,
                protein,
                taxon,
                event,
                bootstrap,
                duplication_confidence,
            });
        }
        let selected_gene = selected_gene.ok_or(Error::Data(
            "The Ensembl tree does not contain the requested gene.",
        ))?;
        let tree = Tree {
            root: 0,
            nodes: tree_nodes,
            name: Some(self.id.clone()),
            default: false,
            unrooted_command: matches!(self.rooted, Some(Value::Bool(false)))
                || self.rooted.as_ref().and_then(Value::as_u64) == Some(0),
        };
        Ok(EnsemblGeneTree {
            accession: self.id,
            tree,
            nodes,
            selected_gene,
            provenance,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_topology_branch_lengths_and_subject_identity() {
        let raw = br#"{
            "id":"ENSGT1","rooted":1,"tree":{"events":{"type":"duplication"},"children":[
                {"id":{"accession":"ENSG01","source":"EnsEMBL"},"branch_length":0.125,
                 "taxonomy":{"scientific_name":"Species one"},"sequence":{"id":[{"accession":"ENSP01","source":"EnsEMBL"}]}},
                {"taxonomy":{"scientific_name":"Species two"}}
            ]}
        }"#;
        let parsed: RawTree = serde_json::from_slice(raw).unwrap();
        let cancel = AtomicBool::new(false);
        let tree = parsed
            .into_tree("ENSG01", crate::tests::provenance(), &cancel)
            .unwrap();
        assert_eq!(tree.tree.nodes[0].children, [1, 2]);
        assert_eq!(tree.tree.nodes[1].branch_length.as_deref(), Some("0.125"));
        assert_eq!(tree.nodes[0].event.as_deref(), Some("duplication"));
        assert_eq!(tree.nodes[1].parent, Some(0));
        assert_eq!(tree.nodes[1].protein.as_deref(), Some("ENSP01"));
        assert_eq!(tree.selected_gene, 1);
        let parsed: RawTree = serde_json::from_slice(raw).unwrap();
        assert!(
            parsed
                .into_tree("ENSG02", crate::tests::provenance(), &cancel)
                .is_err()
        );
    }
}
