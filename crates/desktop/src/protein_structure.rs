//! Interactive structure view for the protein workbench.

mod pae;
mod render;

use cargogene_structure::{
    ModelNumber, Pae, ResidueMap, Scene, Structure, Surface, SurfaceCancellation, SurfaceFilter,
};
use gpui::{
    component::{
        ActiveTheme,
        button::{Button, ButtonVariants},
        menu::{DropdownMenu, PopupMenuItem},
    },
    prelude::FluentBuilder,
    *,
};
use render::{
    ATOM_DISPLAY_LIMIT, AtomAddress, Camera, DisplayOptions, Frame, Representation, atom,
};
use std::{
    cell::RefCell,
    ops::Range,
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

const CANVAS_BG: u32 = 0x18272e;

pub(crate) struct StructurePick(pub usize);

pub(crate) struct StructureView {
    structure: Arc<Structure>,
    reference: Arc<[u8]>,
    verified_range: Option<Range<usize>>,
    pae: Option<Arc<Pae>>,
    scene: Option<Arc<Scene>>,
    map: Option<Arc<ResidueMap>>,
    surface: Option<Result<Arc<Surface>, String>>,
    surface_cancel: Option<SurfaceCancellation>,
    model: Option<ModelNumber>,
    assembly: Option<String>,
    display: DisplayOptions,
    previous_pick: Option<AtomAddress>,
    selected_atom_distance: Option<f64>,
    closest_contact: Option<(String, f64)>,
    measuring: bool,
    frame: Rc<RefCell<Option<Frame>>>,
    drag: Option<Drag>,
    cancel: Option<Arc<AtomicBool>>,
    refresh: u64,
    status: Option<String>,
    show_pae: bool,
    pae_panel: pae::Panel,
    saving: bool,
}

struct Drag {
    last: Point<Pixels>,
    moved: bool,
}

impl EventEmitter<StructurePick> for StructureView {}

impl Drop for StructureView {
    fn drop(&mut self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
        if let Some(cancel) = &self.surface_cancel {
            cancel.cancel();
        }
    }
}

impl StructureView {
    pub(crate) fn new(
        structure: Arc<Structure>,
        reference: Arc<[u8]>,
        verified_range: Option<Range<usize>>,
        pae: Option<Arc<Pae>>,
        cx: &mut Context<Self>,
    ) -> Self {
        let model = structure.model_numbers().next();
        let mut view = Self {
            structure,
            reference,
            verified_range,
            pae,
            model,
            scene: None,
            map: None,
            surface: None,
            surface_cancel: None,
            assembly: None,
            display: DisplayOptions {
                camera: Camera::default(),
                representation: Representation::Cartoon,
                selected_chain: None,
                selection: None,
                selected_atom: None,
                measurement: None,
                ligands: true,
                water: false,
                confidence: false,
            },
            previous_pick: None,
            selected_atom_distance: None,
            closest_contact: None,
            measuring: false,
            frame: Rc::new(RefCell::new(None)),
            drag: None,
            cancel: None,
            refresh: 0,
            status: None,
            show_pae: false,
            pae_panel: pae::Panel::default(),
            saving: false,
        };
        view.load(cx);
        view
    }

    pub(crate) fn set_selection(
        &mut self,
        selection: Option<Range<usize>>,
        cx: &mut Context<Self>,
    ) {
        if self.display.selection != selection {
            self.display.selection = selection;
            self.clear_pick();
            cx.notify();
        }
    }

    pub(crate) fn set_reference(
        &mut self,
        reference: Arc<[u8]>,
        verified_range: Option<Range<usize>>,
        cx: &mut Context<Self>,
    ) {
        if self.reference == reference && self.verified_range == verified_range {
            return;
        }
        self.reference = reference;
        self.verified_range = verified_range;
        self.display.selection = None;
        self.load(cx);
    }

    fn load(&mut self, cx: &mut Context<Self>) {
        let Some(model) = self.model else {
            return;
        };
        if let Some(cancel) = self.cancel.take() {
            cancel.store(true, Ordering::Relaxed);
        }
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = Some(cancel.clone());
        self.refresh = self.refresh.wrapping_add(1);
        let refresh = self.refresh;
        self.status = Some("Loading structure…".into());
        self.scene = None;
        self.map = None;
        self.frame.borrow_mut().take();
        self.cancel_surface();
        self.display.selected_chain = None;
        self.clear_pick();
        let structure = self.structure.clone();
        let assembly = self.assembly.clone();
        let reference = self.reference.clone();
        let verified_range = self.verified_range.clone();
        let task = cx.background_executor().spawn(async move {
            let scene = structure
                .scene(model, assembly.as_deref(), &cancel)
                .map_err(|error| error.to_string())?;
            let map = ResidueMap::new(&scene, &reference, verified_range);
            let mut camera = Camera::default();
            camera.fit(positions(&scene, None));
            Ok::<_, String>((Arc::new(scene), Arc::new(map), camera))
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            let _ = entity.update(cx, |this, cx| {
                if this.refresh != refresh {
                    return;
                }
                this.cancel = None;
                this.status = None;
                match result {
                    Ok((scene, map, camera)) => {
                        this.display.camera = camera;
                        this.scene = Some(scene);
                        this.map = Some(map);
                        this.load_surface(cx);
                    }
                    Err(error) => this.status = Some(error),
                }
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn clear_pick(&mut self) {
        self.display.selected_atom = None;
        self.display.measurement = None;
        self.previous_pick = None;
        self.selected_atom_distance = None;
        self.closest_contact = None;
    }

    fn set_chain(&mut self, chain: Option<usize>, cx: &mut Context<Self>) {
        if self.display.selected_chain == chain {
            return;
        }
        self.display.selected_chain = chain;
        self.frame.borrow_mut().take();
        self.clear_pick();
        self.fit();
        self.load_surface(cx);
        cx.notify();
    }

    fn cancel_surface(&mut self) {
        if self.display.representation == Representation::Surface {
            self.frame.borrow_mut().take();
        }
        if let Some(cancel) = self.surface_cancel.take() {
            cancel.cancel();
        }
        self.surface = None;
    }

    fn load_surface(&mut self, cx: &mut Context<Self>) {
        self.cancel_surface();
        let Some(scene) = self
            .scene
            .clone()
            .filter(|_| self.display.representation == Representation::Surface)
        else {
            return;
        };
        let filter = SurfaceFilter {
            chain: self.display.selected_chain,
            ligands: self.display.ligands,
            water: self.display.water,
        };
        let cancel = SurfaceCancellation::new();
        self.surface_cancel = Some(cancel.clone());
        let job_cancel = cancel.clone();
        let task = cx.background_executor().spawn(async move {
            Surface::from_scene(&scene, filter, job_cancel)
                .map(Arc::new)
                .map_err(|error| error.to_string())
        });
        cx.spawn(async move |entity, cx| {
            let result = task.await;
            if cancel.is_cancelled() {
                return;
            }
            let _ = entity.update(cx, |this, cx| {
                this.surface = Some(result);
                this.surface_cancel = None;
                cx.notify();
            });
        })
        .detach();
    }

    fn fit(&mut self) {
        if let Some(scene) = &self.scene {
            self.display
                .camera
                .fit(positions(scene, self.display.selected_chain));
        }
    }

    fn focus_selection(&mut self, cx: &mut Context<Self>) {
        if let (Some(scene), Some(map), Some(range)) =
            (&self.scene, &self.map, &self.display.selection)
        {
            let chain = self.display.selected_chain;
            let atoms = scene
                .chains
                .iter()
                .enumerate()
                .filter(|(index, _)| chain.is_none_or(|id| id == *index))
                .flat_map(|(chain, item)| {
                    item.residues
                        .iter()
                        .enumerate()
                        .filter(move |(residue, _)| {
                            map.sequence_offset(chain, *residue)
                                .is_some_and(|offset| range.contains(&offset))
                        })
                        .flat_map(|(_, item)| item.atoms.iter().map(|atom| atom.position))
                });
            self.display.camera.fit(atoms);
        } else if let (Some(scene), Some(address)) = (&self.scene, self.display.selected_atom) {
            let residue = &scene.chains[address.chain].residues[address.residue];
            self.display
                .camera
                .fit(residue.atoms.iter().map(|atom| atom.position));
        }
        cx.notify();
    }

    fn pick(&mut self, position: Point<Pixels>, cx: &mut Context<Self>) {
        let picked = self
            .frame
            .borrow()
            .as_ref()
            .and_then(|frame| frame.pick(position));
        let (Some(picked), Some(scene)) = (picked, self.scene.clone()) else {
            return;
        };
        self.display.selected_atom = Some(picked);
        if self.measuring {
            if let Some(previous) = self.previous_pick.take() {
                self.selected_atom_distance =
                    Some(atom(&scene, previous).distance(atom(&scene, picked)));
                self.display.measurement = Some((previous, picked));
            } else {
                self.previous_pick = Some(picked);
                self.selected_atom_distance = None;
                self.display.measurement = None;
            }
        }
        let map = self
            .map
            .as_ref()
            .and_then(|map| map.sequence_offset(picked.chain, picked.residue));
        if let Some(offset) = map {
            self.display.selection = Some(offset..offset + 1);
            cx.emit(StructurePick(offset));
        }
        self.closest_contact = None;
        let refresh = self.refresh;
        let picked_atom = atom(&scene, picked).position;
        let task = cx.background_executor().spawn(async move {
            scene
                .chains
                .iter()
                .enumerate()
                .flat_map(|(chain_index, chain)| {
                    chain
                        .residues
                        .iter()
                        .enumerate()
                        .filter(move |(residue, item)| {
                            !item.is_water
                                && (chain_index != picked.chain || *residue != picked.residue)
                        })
                        .flat_map(move |(_, residue)| {
                            residue
                                .atoms
                                .iter()
                                .filter(|atom| atom.element != "H" && atom.element != "D")
                                .map(move |atom| {
                                    (
                                        chain.instance.as_str(),
                                        residue,
                                        atom,
                                        cargogene_structure::distance(picked_atom, atom.position),
                                    )
                                })
                        })
                })
                .filter(|entry| entry.3 <= 4.0)
                .min_by(|a, b| a.3.total_cmp(&b.3))
                .map(|(chain, residue, atom, distance)| {
                    let insertion = residue
                        .insertion
                        .map_or(String::new(), |code| code.to_string());
                    (
                        format!(
                            "{chain} · {} {}{insertion} · {}",
                            residue.name, residue.author_number, atom.name
                        ),
                        distance,
                    )
                })
        });
        cx.spawn(async move |entity, cx| {
            let contact = task.await;
            let _ = entity.update(cx, |this, cx| {
                if refresh == this.refresh && this.display.selected_atom == Some(picked) {
                    this.closest_contact = contact;
                    cx.notify();
                }
            });
        })
        .detach();
        cx.notify();
    }

    fn snapshot(&mut self, cx: &mut Context<Self>) {
        if self.saving {
            return;
        }
        let Some(snapshot) = self
            .frame
            .borrow()
            .as_ref()
            .map(|frame| frame.svg(CANVAS_BG))
        else {
            return;
        };
        let directory = std::env::current_dir().unwrap_or_else(|_| std::env::temp_dir());
        let picker = cx.prompt_for_new_path(&directory, Some("protein-structure.svg"));
        let executor = cx.background_executor().clone();
        self.saving = true;
        cx.spawn(async move |entity, cx| {
            let result = async {
                let path = picker
                    .await
                    .map_err(|error| error.to_string())?
                    .map_err(|error| error.to_string())?;
                let Some(path) = path else {
                    return Ok::<_, String>(None);
                };
                executor
                    .spawn(async move {
                        use std::io::Write;
                        cargogene_protein_workbench::save(&path, |output| {
                            output.write_all(snapshot.as_bytes())
                        })
                        .map_err(|error| error.to_string())?;
                        Ok(Some(format!("Saved {}", path.display())))
                    })
                    .await
            }
            .await;
            let _ = entity.update(cx, |this, cx| {
                this.saving = false;
                this.status = match result {
                    Ok(status) => status,
                    Err(error) => Some(error),
                };
                cx.notify();
            });
        })
        .detach();
        cx.notify();
    }

    fn controls(&self, cx: &mut Context<Self>) -> Div {
        let models: Vec<_> = self
            .structure
            .model_numbers()
            .map(|number| (format!("Model {}", number.get()), Some(number)))
            .collect();
        let model_label = self.model.map_or_else(
            || "Model".to_owned(),
            |number| format!("Model {}", number.get()),
        );
        let mut assemblies = vec![("Deposited coordinates".to_owned(), None)];
        assemblies.extend(
            self.structure
                .assembly_ids()
                .map(|id| (format!("Assembly {id}"), Some(id.to_owned()))),
        );
        let assembly_label = self.assembly.as_ref().map_or_else(
            || "Deposited coordinates".to_owned(),
            |id| format!("Assembly {id}"),
        );
        let mut chains = vec![("All chains".to_owned(), None)];
        if let Some(scene) = &self.scene {
            chains.extend(scene.chains.iter().enumerate().map(|(index, chain)| {
                let label = if chain.instance.is_empty() {
                    "Unnamed chain".to_owned()
                } else {
                    format!("Chain {}", chain.instance)
                };
                let label = if chain.author == chain.label || chain.label.is_empty() {
                    label
                } else {
                    format!("{label} ({})", chain.label)
                };
                (label, Some(index))
            }));
        }
        let chain_label = chains
            .iter()
            .find(|(_, value)| *value == self.display.selected_chain)
            .map_or_else(|| "All chains".to_owned(), |(name, _)| name.clone());
        let representations = Representation::ALL
            .map(|value| (value.name().to_owned(), value))
            .into();
        let has_confidence = self.scene.as_ref().is_some_and(|scene| {
            scene
                .chains
                .iter()
                .any(|chain| chain.residues.iter().any(|residue| residue.plddt.is_some()))
        });
        let can_focus = self.display.selected_atom.is_some() || self.display.selection.is_some();
        div()
            .flex()
            .flex_wrap()
            .items_center()
            .gap(px(5.0))
            .px(px(6.0))
            .py(px(8.0))
            .when(models.len() > 1, |this| {
                this.child(self.menu(
                    "structure-model",
                    model_label,
                    models,
                    self.model,
                    |this, model, cx| {
                        if this.model != model {
                            this.model = model;
                            this.load(cx);
                        }
                    },
                    cx,
                ))
            })
            .when(assemblies.len() > 1, |this| {
                this.child(self.menu(
                    "structure-assembly",
                    assembly_label,
                    assemblies,
                    self.assembly.clone(),
                    |this, assembly, cx| {
                        if this.assembly != assembly {
                            this.assembly = assembly;
                            this.load(cx);
                        }
                    },
                    cx,
                ))
            })
            .when(chains.len() > 2, |this| {
                this.child(self.menu(
                    "structure-chain",
                    chain_label,
                    chains,
                    self.display.selected_chain,
                    Self::set_chain,
                    cx,
                ))
            })
            .child(self.menu(
                "structure-representation",
                self.display.representation.name().to_owned(),
                representations,
                self.display.representation,
                |this, representation, cx| {
                    if this.display.representation != representation {
                        this.display.representation = representation;
                        this.frame.borrow_mut().take();
                        this.load_surface(cx);
                        cx.notify();
                    }
                },
                cx,
            ))
            .child(
                Button::new("structure-fit")
                    .ghost()
                    .label("Fit")
                    .on_click(cx.listener(|this, _, _, cx| {
                        this.fit();
                        cx.notify();
                    })),
            )
            .when(can_focus, |this| {
                this.child(
                    Button::new("structure-focus")
                        .ghost()
                        .label("Focus")
                        .on_click(cx.listener(|this, _, _, cx| this.focus_selection(cx))),
                )
            })
            .child(
                Button::new("structure-view-options")
                    .ghost()
                    .label("View ▾")
                    .dropdown_menu({
                        let entity = cx.entity().downgrade();
                        let options = self.display.ligands;
                        let water = self.display.water;
                        let confidence = self.display.confidence;
                        let measuring = self.measuring;
                        move |menu, _, _| {
                            let mut menu = menu;
                            for (label, checked, present, key) in [
                                ("Ligands", options, true, 0),
                                ("Water", water, true, 1),
                                ("Color by pLDDT", confidence, has_confidence, 2),
                                ("Measure distance", measuring, true, 3),
                            ] {
                                if !present {
                                    continue;
                                }
                                let view = entity.clone();
                                menu =
                                    menu.item(PopupMenuItem::new(label).checked(checked).on_click(
                                        move |_, _, cx| {
                                            let _ = view.update(cx, |this, cx| {
                                                match key {
                                                    0 => {
                                                        this.display.ligands =
                                                            !this.display.ligands;
                                                        this.load_surface(cx);
                                                    }
                                                    1 => {
                                                        this.display.water = !this.display.water;
                                                        this.frame.borrow_mut().take();
                                                        this.clear_pick();
                                                        this.load_surface(cx);
                                                    }
                                                    2 => {
                                                        this.display.confidence =
                                                            !this.display.confidence
                                                    }
                                                    _ => {
                                                        this.measuring = !this.measuring;
                                                        this.clear_pick();
                                                    }
                                                }
                                                cx.notify();
                                            });
                                        },
                                    ));
                            }
                            let view = entity.clone();
                            menu.separator().item(
                                PopupMenuItem::new("Save SVG snapshot…").on_click(
                                    move |_, _, cx| {
                                        let _ = view.update(cx, |this, cx| this.snapshot(cx));
                                    },
                                ),
                            )
                        }
                    }),
            )
            .when(self.pae.is_some(), |this| {
                this.child(
                    Button::new("structure-pae")
                        .ghost()
                        .label(if self.show_pae {
                            "Show model"
                        } else {
                            "Show PAE"
                        })
                        .on_click(cx.listener(|this, _, _, cx| {
                            this.show_pae = !this.show_pae;
                            cx.notify();
                        })),
                )
            })
    }

    fn menu<T: Clone + Eq + 'static>(
        &self,
        id: &'static str,
        label: String,
        choices: Vec<(String, T)>,
        selected: T,
        set: fn(&mut Self, T, &mut Context<Self>),
        cx: &Context<Self>,
    ) -> impl IntoElement {
        let entity = cx.entity().downgrade();
        Button::new(id)
            .ghost()
            .label(format!("{label} ▾"))
            .dropdown_menu(move |mut menu, _, _| {
                for (name, value) in &choices {
                    let entity = entity.clone();
                    let value = value.clone();
                    menu = menu.item(
                        PopupMenuItem::new(name.clone())
                            .checked(value == selected)
                            .on_click(move |_, _, cx| {
                                let _ = entity.update(cx, |this, cx| set(this, value.clone(), cx));
                            }),
                    );
                }
                menu
            })
    }

    fn scene_panel(
        &self,
        scene: Arc<Scene>,
        map: Arc<ResidueMap>,
        cx: &mut Context<Self>,
    ) -> impl IntoElement {
        let options = self.display.clone();
        let surface = self
            .surface
            .as_ref()
            .and_then(|result| result.as_ref().ok())
            .cloned();
        let frame = self.frame.clone();
        div()
            .id("structure-canvas")
            .relative()
            .flex_1()
            .min_h(px(190.0))
            .overflow_hidden()
            .bg(rgb(CANVAS_BG))
            .on_mouse_down(
                MouseButton::Left,
                cx.listener(|this, event: &MouseDownEvent, _, _| {
                    this.drag = Some(Drag {
                        last: event.position,
                        moved: false,
                    });
                }),
            )
            .on_mouse_up(
                MouseButton::Left,
                cx.listener(|this, event: &MouseUpEvent, _, cx| {
                    if this.drag.take().is_some_and(|drag| !drag.moved) {
                        this.pick(event.position, cx);
                    }
                }),
            )
            .on_mouse_up_out(
                MouseButton::Left,
                cx.listener(|this, _, _, _| {
                    this.drag = None;
                }),
            )
            .on_mouse_move(cx.listener(|this, event: &MouseMoveEvent, _, cx| {
                let Some(drag) = this.drag.as_mut().filter(|_| event.dragging()) else {
                    return;
                };
                let delta = event.position - drag.last;
                if delta.x.abs() + delta.y.abs() >= px(1.0) {
                    drag.moved = true;
                    drag.last = event.position;
                    if event.modifiers.shift {
                        this.display.camera.pan(delta.x.into(), delta.y.into());
                    } else {
                        this.display.camera.rotate(delta.x.into(), delta.y.into());
                    }
                    cx.notify();
                }
            }))
            .on_scroll(cx.listener(|this, event: &ScrollEvent, _, cx| {
                this.display
                    .camera
                    .zoom(event.delta.pixel_delta(px(18.0)).y.into());
                cx.stop_propagation();
                cx.notify();
            }))
            .child(
                canvas(
                    move |bounds, _, _| {
                        Frame::build(&scene, &map, &options, surface.as_deref(), bounds)
                    },
                    move |_, next, window, _| {
                        next.paint(window);
                        *frame.borrow_mut() = Some(next);
                    },
                )
                .absolute()
                .size_full(),
            )
    }

    fn sequence_strip(&self, cx: &mut Context<Self>) -> Div {
        const DISPLAY_RESIDUES: usize = 36;
        let center = self
            .display
            .selection
            .as_ref()
            .map_or(0, |range| range.start);
        let start = center
            .saturating_sub(DISPLAY_RESIDUES / 2)
            .min(self.reference.len().saturating_sub(DISPLAY_RESIDUES));
        let end = (start + DISPLAY_RESIDUES).min(self.reference.len());
        let label_color = cx.theme().muted_foreground;
        div()
            .flex()
            .flex_wrap()
            .items_center()
            .gap_x(px(1.0))
            .px(px(8.0))
            .py(px(4.0))
            .border_t_1()
            .border_color(cx.theme().border)
            .child(
                div()
                    .pr(px(6.0))
                    .text_size(px(12.0))
                    .text_color(label_color)
                    .child((start + 1).to_string()),
            )
            .children(
                self.reference[start..end]
                    .iter()
                    .enumerate()
                    .map(|(index, symbol)| {
                        let offset = start + index;
                        let selected = self
                            .display
                            .selection
                            .as_ref()
                            .is_some_and(|range| range.contains(&offset));
                        Button::new(("structure-residue", offset))
                            .ghost()
                            .w(px(17.0))
                            .h(px(23.0))
                            .px(px(0.0))
                            .accessibility_label(format!("Residue {}", offset + 1))
                            .label(char::from(*symbol).to_string())
                            .when(selected, |button| button.primary())
                            .on_click(cx.listener(move |this, _, _, cx| {
                                this.display.selection = Some(offset..offset + 1);
                                this.display.selected_atom = None;
                                this.closest_contact = None;
                                cx.emit(StructurePick(offset));
                                cx.notify();
                            }))
                    }),
            )
            .child(
                div()
                    .pl(px(6.0))
                    .text_size(px(12.0))
                    .text_color(label_color)
                    .child(end.to_string()),
            )
    }

    fn detail(&self, cx: &App) -> Div {
        let coverage = self
            .map
            .as_ref()
            .filter(|_| !self.reference.is_empty())
            .map(|map| {
                format!(
                    "{} of {} residues mapped",
                    map.coverage(self.display.selected_chain),
                    self.reference.len()
                )
            });
        let selection = self.display.selected_atom.and_then(|picked| {
            let scene = self.scene.as_ref()?;
            let chain = &scene.chains[picked.chain];
            let residue = &chain.residues[picked.residue];
            let atom = atom(scene, picked);
            let insertion = residue
                .insertion
                .map_or(String::new(), |code| code.to_string());
            let sequence = self
                .map
                .as_ref()?
                .sequence_offset(picked.chain, picked.residue)
                .map_or_else(
                    || "".to_owned(),
                    |offset| format!(" · Residue {}", offset + 1),
                );
            let confidence = residue
                .plddt
                .map_or_else(|| "".to_owned(), |value| format!(" · pLDDT {value:.1}"));
            Some(format!(
                "{} · {} {}{insertion} · {}{sequence}{confidence}",
                chain.instance, residue.name, residue.author_number, atom.name
            ))
        });
        let context = self
            .selected_atom_distance
            .map(|distance| format!("Distance {distance:.2} Å"))
            .or_else(|| {
                self.measuring
                    .then(|| "Select two atoms to measure a distance.".to_owned())
            })
            .or_else(|| {
                self.closest_contact
                    .as_ref()
                    .map(|(label, distance)| format!("Nearest contact · {label} · {distance:.2} Å"))
            });
        let surface = self
            .surface
            .as_ref()
            .and_then(|result| result.as_ref().ok())
            .map(|surface| format!("1.4 Å probe · {}", surface.radius_model));
        div()
            .flex()
            .flex_wrap()
            .gap(px(10.0))
            .px(px(8.0))
            .py(px(5.0))
            .text_size(px(12.0))
            .text_color(cx.theme().muted_foreground)
            .when_some(coverage, |this, text| this.child(text))
            .when_some(selection, |this, text| this.child(text))
            .when_some(context, |this, text| this.child(text))
            .when_some(surface, |this, text| this.child(text))
            .when(self.display.confidence, |this| this.child("pLDDT · Blue ≥90 · Light blue 70–89 · Yellow 50–69 · Orange <50 · Gray unavailable"))
    }
}

impl Render for StructureView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let scene = self.scene.clone();
        let map = self.map.clone();
        let atlas = self.pae.clone();
        let rendered = if let Some(pae) = atlas.filter(|_| self.show_pae) {
            pae::panel(pae, &self.pae_panel, cx).into_any_element()
        } else if let (Some(scene), Some(map)) = (scene, map) {
            let atom_count = scene
                .chains
                .iter()
                .enumerate()
                .filter(|(index, _)| self.display.selected_chain.is_none_or(|id| id == *index))
                .flat_map(|(_, chain)| &chain.residues)
                .filter(|residue| {
                    (!residue.is_ligand || self.display.ligands)
                        && (!residue.is_water || self.display.water)
                        && (!self.display.representation.uses_trace()
                            || residue.amino_acid.is_none())
                })
                .map(|residue| residue.atoms.len())
                .sum::<usize>();
            if self.display.representation == Representation::Surface
                && self.surface.as_ref().is_none_or(|value| value.is_err())
            {
                let message = self
                    .surface
                    .as_ref()
                    .and_then(|result| result.as_ref().err())
                    .cloned()
                    .unwrap_or_else(|| "Calculating surface…".to_owned());
                div()
                    .flex_1()
                    .flex()
                    .items_center()
                    .justify_center()
                    .text_color(cx.theme().muted_foreground)
                    .child(message)
                    .into_any_element()
            } else if atom_count > ATOM_DISPLAY_LIMIT
                && !self.display.representation.uses_trace()
                && self.display.representation != Representation::Surface
            {
                div()
                    .flex_1()
                    .flex()
                    .items_center()
                    .justify_center()
                    .text_color(cx.theme().muted_foreground)
                    .child("Select a chain to view individual atoms.")
                    .into_any_element()
            } else {
                self.scene_panel(scene, map, cx).into_any_element()
            }
        } else {
            div().flex_1().into_any_element()
        };
        div()
            .size_full()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .min_w_0()
            .child(self.controls(cx))
            .when_some(self.status.clone(), |this, status| {
                this.child(crate::ui::status_bar(status, cx))
            })
            .child(rendered)
            .when(!self.show_pae && !self.reference.is_empty(), |this| {
                this.child(self.sequence_strip(cx))
            })
            .when(!self.show_pae, |this| this.child(self.detail(cx)))
    }
}

fn positions(scene: &Scene, chain: Option<usize>) -> impl Iterator<Item = [f64; 3]> + '_ {
    scene
        .chains
        .iter()
        .enumerate()
        .filter(move |(index, _)| chain.is_none_or(|selected| selected == *index))
        .flat_map(|(_, chain)| &chain.residues)
        .filter(|residue| !residue.is_water)
        .flat_map(|residue| residue.atoms.iter().map(|atom| atom.position))
}
