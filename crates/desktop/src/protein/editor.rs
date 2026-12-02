use cargogene_protein::{
    FeatureKind, FeatureLocation, ProteinFeature, ProteinRecord, ResidueRange,
};
use gpui::{
    AppContext, Context, Div, Entity, ParentElement, Styled, Subscription, Window,
    component::{
        ActiveTheme, Sizable,
        input::{Input, InputEvent, InputState},
    },
    div,
    prelude::FluentBuilder,
    px,
};

use super::ProteinViewer;

#[derive(Clone, Copy)]
pub(super) enum EditTarget {
    Replace(ResidueRange),
    Create(ResidueRange),
    Update(usize),
}

pub(super) struct Editor {
    target: Option<EditTarget>,
    primary: Entity<InputState>,
    kind: Entity<InputState>,
    location: Entity<InputState>,
    description: Entity<InputState>,
    note: Option<String>,
}

impl Editor {
    pub(super) fn new(window: &mut Window, cx: &mut Context<ProteinViewer>) -> Self {
        Self {
            target: None,
            primary: cx.new(|cx| InputState::new(window, cx)),
            kind: cx.new(|cx| InputState::new(window, cx).placeholder("Annotation type")),
            location: cx.new(|cx| InputState::new(window, cx).placeholder("Position")),
            description: cx.new(|cx| InputState::new(window, cx).placeholder("Description")),
            note: None,
        }
    }

    pub(super) fn subscribe(&self, cx: &mut Context<ProteinViewer>) -> [Subscription; 4] {
        let inputs = [&self.primary, &self.kind, &self.location, &self.description];
        inputs.map(|input| {
            cx.subscribe(input, |this, _, event, cx| {
                if matches!(event, InputEvent::PressEnter { .. }) {
                    this.apply_edit(cx);
                }
            })
        })
    }

    pub(super) fn close(&mut self) {
        self.target = None;
        self.note = None;
    }

    fn set_fields(
        &mut self,
        values: [String; 4],
        window: &mut Window,
        cx: &mut Context<ProteinViewer>,
    ) {
        let inputs = [&self.primary, &self.kind, &self.location, &self.description];
        for (input, value) in inputs.into_iter().zip(values) {
            input.update(cx, |input, cx| input.set_value(value, window, cx));
        }
        self.primary.update(cx, |input, cx| input.focus(window, cx));
    }

    fn annotation(
        &self,
        old: Option<&ProteinFeature>,
        length: usize,
        cx: &Context<ProteinViewer>,
    ) -> Result<ProteinFeature, &'static str> {
        let name = self.primary.read(cx).value();
        let kind = self.kind.read(cx).value();
        let coordinates = self.location.read(cx).value();
        let description = self.description.read(cx).value();
        if name.trim().is_empty() {
            return Err("Enter an annotation name.");
        }
        let location = if let Some(previous) =
            old.filter(|feature| feature.location.to_string() == coordinates.trim())
        {
            previous.location.clone()
        } else {
            let (location, _) = FeatureLocation::from_position_text(coordinates.trim())
                .and_then(|location| location.bounds().map(|range| (location, range)))
                .filter(|(_, range)| range.end() <= length)
                .ok_or("Enter a position in this protein. Use 12 for a site, 12–18 for a range, or 12~18 for a pair. Separate parts with commas.")?;
            location
        };
        let kind = if kind.trim().is_empty() {
            FeatureKind::Other("Annotation".into())
        } else {
            FeatureKind::from_name(kind.trim())
        };
        let mut feature = old
            .cloned()
            .unwrap_or_else(|| ProteinFeature::new(kind.clone(), name.trim(), location.clone()));
        if feature.location != location {
            feature.stale = false;
        }
        feature.label = name.trim().into();
        feature.kind = kind;
        feature.location = location;
        feature.description = (!description.trim().is_empty()).then(|| description.trim().into());
        Ok(feature)
    }
}

impl ProteinViewer {
    pub(super) fn begin_edit(
        &mut self,
        target: EditTarget,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        let Some(record) = self.active_record() else {
            return;
        };
        let fields = match target {
            EditTarget::Replace(range) => {
                let Some(symbols) = record.sequence.slice(range) else {
                    return;
                };
                [
                    String::from_utf8_lossy(symbols).into_owned(),
                    String::new(),
                    String::new(),
                    String::new(),
                ]
            }
            EditTarget::Create(range) => [
                String::new(),
                "Annotation".into(),
                FeatureLocation::Span(range).to_string(),
                String::new(),
            ],
            EditTarget::Update(index) => {
                let Some(feature) = record
                    .features
                    .get(index)
                    .filter(|feature| feature.source.is_none())
                else {
                    return;
                };
                [
                    feature.label.clone(),
                    feature.kind.name().into(),
                    feature.location.to_string(),
                    feature.description.clone().unwrap_or_default(),
                ]
            }
        };
        self.editor.target = Some(target);
        self.editor.note = None;
        self.editor.set_fields(fields, window, cx);
        cx.notify();
    }

    pub(super) fn apply_edit(&mut self, cx: &mut Context<Self>) {
        let Some(target) = self.editor.target else {
            return;
        };
        let Some(mut updated) = self.active_record().cloned() else {
            return;
        };
        let result = match target {
            EditTarget::Replace(range) => self.update_sequence(&mut updated, range, cx),
            EditTarget::Create(_) => self.update_annotation(&mut updated, None, cx),
            EditTarget::Update(index) => self.update_annotation(&mut updated, Some(index), cx),
        };
        match result {
            Ok(selection) => {
                if self.active_record() == Some(&updated) {
                    self.editor.close();
                } else {
                    self.replace_record(updated, cx);
                }
                self.select(selection, cx);
            }
            Err(error) => {
                self.editor.note = Some(error);
                cx.notify();
            }
        }
    }

    fn update_sequence(
        &mut self,
        record: &mut ProteinRecord,
        range: ResidueRange,
        cx: &Context<Self>,
    ) -> Result<Option<ResidueRange>, String> {
        let original_length = record.sequence.len();
        let value = self.editor.primary.read(cx).value();
        record
            .replace_residues(range, value.trim().as_bytes())
            .map_err(|error| error.to_string())?;
        let unchanged_residues = original_length - range.len();
        let inserted = record.sequence.len() - unchanged_residues;
        let start = range.start().offset();
        self.feature_index = None;
        Ok(ResidueRange::new(start, start + inserted))
    }

    fn update_annotation(
        &mut self,
        record: &mut ProteinRecord,
        index: Option<usize>,
        cx: &Context<Self>,
    ) -> Result<Option<ResidueRange>, String> {
        let previous = index.and_then(|index| record.features.get(index));
        let feature = self
            .editor
            .annotation(previous, record.sequence.len(), cx)?;
        let range = feature.location.bounds();
        if let Some(previous) = index.and_then(|index| record.features.get_mut(index)) {
            *previous = feature;
            self.feature_index = index;
        } else {
            self.feature_index = Some(record.features.len());
            record.features.push(feature);
        }
        Ok(range)
    }

    pub(super) fn edit_form(&self, cx: &Context<Self>) -> Div {
        let Some(target) = self.editor.target else {
            return div();
        };
        let annotation = !matches!(target, EditTarget::Replace(_));
        let title = match target {
            EditTarget::Replace(range) => format!("Replacement for residues {range}"),
            EditTarget::Create(_) | EditTarget::Update(_) => "Annotation name".into(),
        };
        div()
            .flex()
            .flex_col()
            .gap(px(6.))
            .p(px(8.))
            .bg(cx.theme().muted)
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap(px(8.))
                    .child(field(&title, &self.editor.primary).flex_1().min_w(px(144.)))
                    .when(annotation, |form| {
                        form.child(field("Type", &self.editor.kind).w(px(150.)))
                            .child(field("Position", &self.editor.location).w(px(148.)))
                    }),
            )
            .when(annotation, |form| {
                form.child(field("Description", &self.editor.description))
            })
            .children(self.editor.note.clone())
            .child(
                div()
                    .flex()
                    .gap(px(6.))
                    .justify_end()
                    .child(self.button(
                        "protein-edit-cancel",
                        "Cancel",
                        cx.listener(|this, _, _, cx| {
                            this.editor.close();
                            cx.notify();
                        }),
                    ))
                    .child(self.button(
                        "protein-edit-save",
                        "Save",
                        cx.listener(|this, _, _, cx| this.apply_edit(cx)),
                    )),
            )
    }
}

fn field(label: &str, state: &Entity<InputState>) -> Div {
    div()
        .flex()
        .flex_col()
        .gap(px(3.))
        .child(label.to_owned())
        .child(Input::new(state).small())
}
