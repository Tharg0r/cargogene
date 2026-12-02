use super::{PAGE_SIZE, ReferenceView, Request, Results, result_row, section_title, source_row};
use crate::ui;
use cargogene_protein_reference::{Database, EnsemblGeneTree};
use gpui::{component::ActiveTheme, prelude::FluentBuilder, *};
use std::collections::HashSet;

pub(super) struct GeneTreeView {
    data: EnsemblGeneTree,
    expanded: HashSet<usize>,
}

impl GeneTreeView {
    pub(super) fn new(data: EnsemblGeneTree) -> Self {
        let mut expanded = HashSet::new();
        let mut current = data.nodes[data.selected_gene].parent;
        while let Some(node) = current {
            expanded.insert(node);
            current = data.nodes[node].parent;
        }
        Self { data, expanded }
    }

    pub(super) fn subject_page(&self) -> usize {
        self.visible()
            .iter()
            .position(|(index, _)| *index == self.data.selected_gene)
            .unwrap_or_default()
            / PAGE_SIZE
    }

    fn visible(&self) -> Vec<(usize, usize)> {
        let mut output = Vec::new();
        let mut pending = vec![(self.data.tree.root, 0)];
        while let Some((index, depth)) = pending.pop() {
            output.push((index, depth));
            if self.expanded.contains(&index) {
                pending.extend(
                    self.data.tree.nodes[index]
                        .children
                        .iter()
                        .rev()
                        .map(|&child| (child, depth + 1)),
                );
            }
        }
        output
    }

    pub(super) fn render(&self, parent: &ReferenceView, cx: &Context<ReferenceView>) -> Div {
        let results = Results::GeneTree;
        let entries = self.visible();
        let page = parent.page_range(results, entries.len());
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .child(section_title("Gene tree"))
            .child(div().text_color(cx.theme().muted_foreground).child(format!(
                "Ensembl Compara · {} · {} nodes{}",
                self.data.accession,
                self.data.nodes.len(),
                if self.data.tree.unrooted_command {
                    " · Unrooted"
                } else {
                    ""
                },
            )))
            .child(parent.pages(results, entries.len(), cx))
            .children(
                entries[page]
                    .iter()
                    .map(|&(index, depth)| self.row(index, depth, cx)),
            )
            .child(source_row("gene-tree-source", &self.data.provenance, cx))
    }

    fn row(&self, index: usize, depth: usize, cx: &Context<ReferenceView>) -> Div {
        let branch = &self.data.tree.nodes[index];
        let entry = &self.data.nodes[index];
        let label = branch.label.as_deref().unwrap_or("Branch");
        let mut details = Vec::new();
        if let Some(taxon) = entry.taxon.as_deref().filter(|taxon| *taxon != label) {
            details.push(taxon.to_owned());
        }
        if let Some(event) = &entry.event {
            details.push(event.replace('_', " "));
        }
        if let Some(gene) = &entry.gene {
            details.push(gene.clone());
        }
        if let Some(distance) = &branch.branch_length {
            details.push(format!("Branch length {distance}"));
        }
        if let Some(support) = entry.bootstrap {
            details.push(format!("Bootstrap {support}"));
        }
        if let Some(confidence) = entry.duplication_confidence {
            details.push(format!("Duplication confidence {confidence}"));
        }
        let selected = index == self.data.selected_gene;
        let expanded = self.expanded.contains(&index);
        div()
            .flex()
            .flex_col()
            .pl(px((depth.min(12) * 12) as f32))
            .when(selected, |row| row.bg(cx.theme().accent))
            .child(
                result_row(label.to_owned(), cx)
                    .when(selected, |row| {
                        row.child(
                            div()
                                .text_color(cx.theme().muted_foreground)
                                .child("Current gene"),
                        )
                    })
                    .when(!branch.children.is_empty(), |row| {
                        row.child(ui::action_button(
                            ("toggle-gene-branch", index),
                            if expanded { "Collapse" } else { "Expand" },
                            cx.listener(move |this, _, _, cx| {
                                if let Some(tree) = &mut this.gene_tree {
                                    if !tree.expanded.remove(&index) {
                                        tree.expanded.insert(index);
                                    }
                                    let last = tree.visible().len().saturating_sub(1) / PAGE_SIZE;
                                    let page = &mut this.pages[Results::GeneTree as usize];
                                    *page = (*page).min(last);
                                    cx.notify();
                                }
                            }),
                            cx,
                        ))
                    })
                    .when_some(entry.protein.clone(), |row, id| {
                        row.child(ui::action_button(
                            ("open-tree-protein", index),
                            "Open protein",
                            cx.listener(move |this, _, _, cx| {
                                this.run(Request::Lookup(Database::Ensembl, id.clone()), cx);
                            }),
                            cx,
                        ))
                    }),
            )
            .when(!details.is_empty(), |row| {
                row.child(
                    div()
                        .text_color(cx.theme().muted_foreground)
                        .child(details.join(" · ")),
                )
            })
    }
}
