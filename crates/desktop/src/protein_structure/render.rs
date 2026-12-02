//! Draw the molecular scene and find the atom under the pointer.

use cargogene_structure::{Residue, ResidueMap, Scene, SecondaryStructure, Surface, distance};
use gpui::*;
use std::{fmt::Write as _, ops::Range};

const CHAIN_COLORS: [u32; 8] = [
    0x498c82, 0x9871ad, 0xbf8d4a, 0x517fac, 0xb7616c, 0x728a4b, 0x528fa1, 0x9c7565,
];
const SELECTION: u32 = 0xffc167;
const ATOM_DISPLAY_LIMIT: usize = 14_000;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Representation {
    Cartoon,
    Backbone,
    Atoms,
    SpaceFill,
    Surface,
}

impl Representation {
    pub(super) const ALL: [Self; 5] = [
        Self::Cartoon,
        Self::Backbone,
        Self::Atoms,
        Self::SpaceFill,
        Self::Surface,
    ];

    pub(super) fn uses_trace(self) -> bool {
        matches!(self, Self::Cartoon | Self::Backbone)
    }

    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Cartoon => "Cartoon",
            Self::Backbone => "Backbone",
            Self::Atoms => "Atoms",
            Self::SpaceFill => "Space fill",
            Self::Surface => "Solvent-accessible surface",
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct Camera {
    pub(super) center: [f64; 3],
    pub(super) radius: f64,
    yaw: f64,
    pitch: f64,
    zoom: f64,
    pan: [f32; 2],
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            center: [0.0; 3],
            radius: 1.0,
            yaw: -0.3,
            pitch: 0.2,
            zoom: 1.0,
            pan: [0.0; 2],
        }
    }
}

impl Camera {
    pub(super) fn fit(&mut self, positions: impl Iterator<Item = [f64; 3]>) {
        let mut minimum = [f64::INFINITY; 3];
        let mut maximum = [f64::NEG_INFINITY; 3];
        for position in positions {
            for axis in 0..3 {
                minimum[axis] = minimum[axis].min(position[axis]);
                maximum[axis] = maximum[axis].max(position[axis]);
            }
        }
        if minimum[0].is_finite() {
            self.center = std::array::from_fn(|axis| (minimum[axis] + maximum[axis]) * 0.5);
            self.radius = (0.5 * distance(minimum, maximum)).max(2.0);
        }
        self.zoom = 1.0;
        self.pan = [0.0; 2];
    }

    pub(super) fn rotate(&mut self, x: f32, y: f32) {
        self.yaw += f64::from(x) * 0.013;
        self.pitch += f64::from(y) * 0.013;
    }

    pub(super) fn pan(&mut self, x: f32, y: f32) {
        self.pan[0] += x;
        self.pan[1] += y;
    }

    pub(super) fn zoom(&mut self, delta: f32) {
        self.zoom = (self.zoom * (f64::from(delta) * 0.005).exp()).clamp(0.13, 30.0);
    }
}

struct Projection {
    center: [f64; 3],
    sin_yaw: f64,
    cos_yaw: f64,
    sin_pitch: f64,
    cos_pitch: f64,
    origin: Point<Pixels>,
    scale: f64,
}

impl Projection {
    fn new(camera: Camera, bounds: Bounds<Pixels>) -> Self {
        let (sin_yaw, cos_yaw) = camera.yaw.sin_cos();
        let (sin_pitch, cos_pitch) = camera.pitch.sin_cos();
        let viewport = f64::from(f32::from(bounds.size.width.min(bounds.size.height)));
        Self {
            center: camera.center,
            sin_yaw,
            cos_yaw,
            sin_pitch,
            cos_pitch,
            origin: bounds.center() + point(px(camera.pan[0]), px(camera.pan[1])),
            scale: viewport * 0.44 * camera.zoom / camera.radius,
        }
    }

    fn axes(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let horizontal = x * self.cos_yaw - z * self.sin_yaw;
        let vertical_depth = x * self.sin_yaw + z * self.cos_yaw;
        let vertical = y * self.cos_pitch - vertical_depth * self.sin_pitch;
        let depth = vertical_depth * self.cos_pitch + y * self.sin_pitch;
        [horizontal, vertical, depth]
    }

    fn point(&self, position: [f64; 3]) -> Projected {
        let [horizontal, vertical, depth] = self.axes(std::array::from_fn(|axis| {
            position[axis] - self.center[axis]
        }));
        Projected {
            point: self.origin
                + point(
                    px((horizontal * self.scale) as f32),
                    px((-vertical * self.scale) as f32),
                ),
            depth: depth as f32,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct AtomAddress {
    pub(super) chain: usize,
    pub(super) residue: usize,
    pub(super) atom: usize,
}

#[derive(Clone, Copy)]
struct Projected {
    point: Point<Pixels>,
    depth: f32,
}

struct Dot {
    projection: Projected,
    color: u32,
    radius: Pixels,
    address: AtomAddress,
}

struct Segment {
    start: Projected,
    end: Projected,
    color: u32,
    width: Pixels,
}

struct Ribbon {
    corners: [Point<Pixels>; 4],
    color: u32,
    depth: f32,
}

enum Shape {
    Dot(Dot),
    Segment(Segment),
    Ribbon(Ribbon),
}

impl Shape {
    fn depth(&self) -> f32 {
        match self {
            Self::Dot(dot) => dot.projection.depth,
            Self::Segment(segment) => (segment.start.depth + segment.end.depth) * 0.5,
            Self::Ribbon(ribbon) => ribbon.depth,
        }
    }
}

pub(super) struct Frame {
    bounds: Bounds<Pixels>,
    shapes: Vec<Shape>,
}

#[derive(Clone)]
pub(super) struct DisplayOptions {
    pub(super) camera: Camera,
    pub(super) representation: Representation,
    pub(super) selected_chain: Option<usize>,
    pub(super) selection: Option<Range<usize>>,
    pub(super) selected_atom: Option<AtomAddress>,
    pub(super) measurement: Option<(AtomAddress, AtomAddress)>,
    pub(super) ligands: bool,
    pub(super) water: bool,
    pub(super) confidence: bool,
}

impl DisplayOptions {
    fn includes_chain(&self, chain: usize) -> bool {
        self.selected_chain.is_none_or(|selected| selected == chain)
    }

    fn includes_residue(&self, residue: &Residue) -> bool {
        (!residue.is_water || self.water) && (!residue.is_ligand || self.ligands)
    }

    fn draws_trace(&self, residue: &Residue) -> bool {
        self.representation.uses_trace() && residue.amino_acid.is_some()
    }

    pub(super) fn atoms_exceed_limit(&self, scene: &Scene) -> bool {
        self.representation != Representation::Surface
            && scene
                .chains
                .iter()
                .enumerate()
                .filter(|(index, _)| self.includes_chain(*index))
                .flat_map(|(_, chain)| &chain.residues)
                .filter(|residue| self.includes_residue(residue) && !self.draws_trace(residue))
                .flat_map(|residue| &residue.atoms)
                .filter(|atom| shows_element(&atom.element))
                .nth(ATOM_DISPLAY_LIMIT)
                .is_some()
    }
}

fn shows_element(element: &str) -> bool {
    !matches!(element, "H" | "D")
}

impl Frame {
    pub(super) fn build(
        scene: &Scene,
        map: &ResidueMap,
        options: &DisplayOptions,
        surface: Option<&Surface>,
        bounds: Bounds<Pixels>,
    ) -> Self {
        let projection = Projection::new(options.camera, bounds);
        let mut shapes = Vec::new();
        if let Some(surface) = surface {
            for sample in &surface.points {
                let address = AtomAddress {
                    chain: sample.chain,
                    residue: sample.residue,
                    atom: sample.atom,
                };
                let residue = &scene.chains[sample.chain].residues[sample.residue];
                let color =
                    residue_color(map, options, address, residue, chain_color(address.chain));
                let [x, y, z] = projection.axes(sample.normal.map(f64::from));
                let light = (0.25 * -x + 0.34 * y + 0.9 * z).clamp(0.0, 1.0);
                shapes.push(Shape::Dot(Dot {
                    projection: projection.point(sample.position.map(f64::from)),
                    radius: px((projection.scale * 0.43).clamp(1.0, 9.0) as f32),
                    color: shade(color, light),
                    address,
                }));
            }
            sort_and_measure(&mut shapes, scene, options, &projection);
            return Self { bounds, shapes };
        }
        for (chain_index, chain) in scene.chains.iter().enumerate() {
            if !options.includes_chain(chain_index) {
                continue;
            }
            let mut last = None;
            for (residue_index, residue) in chain.residues.iter().enumerate() {
                if !options.includes_residue(residue) {
                    continue;
                }
                let selected =
                    map.sequence_offset(chain_index, residue_index)
                        .is_some_and(|offset| {
                            options
                                .selection
                                .as_ref()
                                .is_some_and(|range| range.contains(&offset))
                        });
                let address = |atom| AtomAddress {
                    chain: chain_index,
                    residue: residue_index,
                    atom,
                };
                if options.draws_trace(residue) {
                    let Some((index, atom)) = residue
                        .atoms
                        .iter()
                        .enumerate()
                        .find(|(_, atom)| atom.name == "CA")
                    else {
                        last = None;
                        continue;
                    };
                    let color = residue_color(
                        map,
                        options,
                        address(index),
                        residue,
                        chain_color(chain_index),
                    );
                    let current = projection.point(atom.position);
                    if let Some((previous_projection, previous_position, previous_residue)) = last
                        && adjacent(previous_residue, residue)
                        && distance(previous_position, atom.position) <= 4.8
                    {
                        if options.representation == Representation::Cartoon {
                            if let Some(ribbon) = cartoon(
                                &projection,
                                previous_projection,
                                current,
                                previous_residue,
                                residue,
                                color,
                            ) {
                                shapes.push(Shape::Ribbon(ribbon));
                            }
                        } else {
                            shapes.push(Shape::Segment(Segment {
                                start: previous_projection,
                                end: current,
                                color,
                                width: px(3.0),
                            }));
                        }
                    }
                    let marked = options.selected_atom == Some(address(index));
                    let radius = if selected || marked { 5.0 } else { 2.5 };
                    shapes.push(Shape::Dot(Dot {
                        projection: current,
                        radius: px(radius),
                        color,
                        address: address(index),
                    }));
                    last = Some((current, atom.position, residue));
                    continue;
                }
                last = None;
                for (index, atom) in residue.atoms.iter().enumerate() {
                    if !shows_element(&atom.element) {
                        continue;
                    }
                    let radius = if options.representation == Representation::SpaceFill {
                        (projection.scale * atomic_radius(&atom.element)).max(1.0) as f32
                    } else {
                        3.1
                    };
                    let color = residue_color(
                        map,
                        options,
                        address(index),
                        residue,
                        element_color(&atom.element),
                    );
                    shapes.push(Shape::Dot(Dot {
                        projection: projection.point(atom.position),
                        radius: px(radius),
                        color,
                        address: address(index),
                    }));
                }
            }
        }
        sort_and_measure(&mut shapes, scene, options, &projection);
        Self { bounds, shapes }
    }

    pub(super) fn paint(&self, window: &mut Window) {
        for shape in &self.shapes {
            match shape {
                Shape::Ribbon(ribbon) => {
                    let mut path = PathBuilder::fill();
                    path.move_to(ribbon.corners[0]);
                    for &corner in &ribbon.corners[1..] {
                        path.line_to(corner);
                    }
                    path.close();
                    if let Ok(path) = path.build() {
                        window.paint_path(path, rgb(ribbon.color));
                    }
                }
                Shape::Segment(segment) => {
                    let mut path = PathBuilder::stroke(segment.width);
                    path.move_to(segment.start.point);
                    path.line_to(segment.end.point);
                    if let Ok(path) = path.build() {
                        window.paint_path(path, rgb(segment.color));
                    }
                }
                Shape::Dot(dot) => {
                    let offset = point(dot.radius, dot.radius);
                    let point = dot.projection.point;
                    let bounds = Bounds::from_corners(point - offset, point + offset);
                    window.paint_quad(quad(
                        bounds,
                        Corners::all(dot.radius),
                        rgb(dot.color),
                        Edges::all(px(0.0)),
                        transparent_black(),
                        BorderStyle::default(),
                    ));
                }
            }
        }
    }

    pub(super) fn pick(&self, point: Point<Pixels>) -> Option<AtomAddress> {
        self.shapes.iter().rev().find_map(|shape| {
            let Shape::Dot(dot) = shape else {
                return None;
            };
            let delta = dot.projection.point - point;
            let x = f32::from(delta.x);
            let y = f32::from(delta.y);
            let radius = f32::from(dot.radius).max(5.0);
            (x * x + y * y <= radius * radius).then_some(dot.address)
        })
    }

    pub(super) fn svg(&self, background: u32) -> String {
        let width = f32::from(self.bounds.size.width);
        let height = f32::from(self.bounds.size.height);
        let mut svg = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" overflow="hidden"><rect width="100%" height="100%" fill="#{background:06x}"/>"##
        );
        let relative = |position: Point<Pixels>| {
            let point = position - self.bounds.origin;
            (f32::from(point.x), f32::from(point.y))
        };
        for shape in &self.shapes {
            match shape {
                Shape::Ribbon(ribbon) => {
                    let color = ribbon.color;
                    let [(x1, y1), (x2, y2), (x3, y3), (x4, y4)] = ribbon.corners.map(relative);
                    let _ = write!(
                        svg,
                        r##"<polygon points="{x1:.2},{y1:.2} {x2:.2},{y2:.2} {x3:.2},{y3:.2} {x4:.2},{y4:.2}" fill="#{color:06x}"/>"##
                    );
                }
                Shape::Dot(dot) => {
                    let (x, y) = relative(dot.projection.point);
                    let color = dot.color;
                    let radius = f32::from(dot.radius);
                    let _ = write!(
                        svg,
                        r##"<circle cx="{x:.2}" cy="{y:.2}" r="{radius:.2}" fill="#{color:06x}"/>"##
                    );
                }
                Shape::Segment(segment) => {
                    let (x1, y1) = relative(segment.start.point);
                    let (x2, y2) = relative(segment.end.point);
                    let color = segment.color;
                    let width = f32::from(segment.width);
                    let _ = write!(
                        svg,
                        r##"<line x1="{x1:.2}" y1="{y1:.2}" x2="{x2:.2}" y2="{y2:.2}" stroke="#{color:06x}" stroke-width="{width:.2}"/>"##
                    );
                }
            }
        }
        svg.push_str("</svg>\n");
        svg
    }
}

fn sort_and_measure(
    shapes: &mut Vec<Shape>,
    scene: &Scene,
    options: &DisplayOptions,
    projection: &Projection,
) {
    shapes.sort_unstable_by(|a, b| a.depth().total_cmp(&b.depth()));
    if let Some((first, second)) = options.measurement {
        shapes.push(Shape::Segment(Segment {
            start: projection.point(atom(scene, first).position),
            end: projection.point(atom(scene, second).position),
            color: SELECTION,
            width: px(1.5),
        }));
    }
}

fn residue_color(
    map: &ResidueMap,
    options: &DisplayOptions,
    address: AtomAddress,
    residue: &Residue,
    fallback: u32,
) -> u32 {
    let selected = map
        .sequence_offset(address.chain, address.residue)
        .is_some_and(|offset| {
            options
                .selection
                .as_ref()
                .is_some_and(|range| range.contains(&offset))
        });
    if selected || options.selected_atom == Some(address) {
        SELECTION
    } else if options.confidence {
        confidence_color(residue.plddt)
    } else {
        fallback
    }
}

fn chain_color(index: usize) -> u32 {
    CHAIN_COLORS[index % CHAIN_COLORS.len()]
}

fn cartoon(
    projection: &Projection,
    start: Projected,
    end: Projected,
    first: &Residue,
    second: &Residue,
    color: u32,
) -> Option<Ribbon> {
    let delta = end.point - start.point;
    let [x, y] = [f32::from(delta.x), f32::from(delta.y)];
    let length = x.hypot(y);
    if length <= f32::EPSILON {
        return None;
    }
    let width = |residue: &Residue| {
        let width = match residue.secondary {
            Some(SecondaryStructure::Helix) => 0.8,
            Some(SecondaryStructure::Sheet) => 1.1,
            None => 0.2,
        };
        (projection.scale * width).clamp(1.2, 13.0) as f32
    };
    let (mut width_before, mut width_after) = (width(first), width(second));
    if first.secondary == Some(SecondaryStructure::Sheet) && second.secondary != first.secondary {
        width_before *= 1.35;
        width_after = 0.0;
    }
    let edge = |width| point(px(-y * width / length), px(x * width / length));
    let edge_before = edge(width_before);
    let edge_after = edge(width_after);
    let angle = (f64::from(y.abs() / length) + 1.0) * 0.5;
    Some(Ribbon {
        corners: [
            start.point + edge_before,
            end.point + edge_after,
            end.point - edge_after,
            start.point - edge_before,
        ],
        color: shade(color, angle),
        depth: (start.depth + end.depth) * 0.5,
    })
}

fn shade(color: u32, light: f64) -> u32 {
    let brightness = 0.5 + light * 0.5;
    [16, 8, 0]
        .into_iter()
        .map(|shift| ((f64::from((color >> shift) & 255) * brightness).round() as u32) << shift)
        .fold(0, |color, channel| color | channel)
}

pub(super) fn atom(scene: &Scene, address: AtomAddress) -> &cargogene_structure::Atom {
    &scene.chains[address.chain].residues[address.residue].atoms[address.atom]
}

fn adjacent(first: &Residue, second: &Residue) -> bool {
    if let (Some(first), Some(second)) = (first.sequence_offset, second.sequence_offset) {
        return first.checked_add(1) == Some(second);
    }
    if first.author_number == second.author_number {
        return first.insertion < second.insertion;
    }
    first.author_number.checked_add(1) == Some(second.author_number)
}

fn confidence_color(plddt: Option<f32>) -> u32 {
    match plddt {
        Some(value) if value >= 90.0 => 0x365eb3,
        Some(value) if value >= 70.0 => 0x66a4d5,
        Some(value) if value >= 50.0 => 0xe7be54,
        Some(_) => 0xe9824f,
        None => 0x8995a0,
    }
}

fn element_color(element: &str) -> u32 {
    match element {
        "C" => 0x8292a3,
        "O" => 0xc85961,
        "N" => 0x5d85c8,
        "S" => 0xccaa50,
        "P" => 0xc9874f,
        "H" => 0xd8dfe6,
        _ => 0x67a997,
    }
}

fn atomic_radius(element: &str) -> f64 {
    match element {
        "C" => 1.70,
        "O" => 1.52,
        "N" => 1.55,
        "S" | "P" => 1.80,
        "H" => 1.20,
        _ => 1.65,
    }
}

#[cfg(test)]
mod tests {
    use super::{
        ATOM_DISPLAY_LIMIT, AtomAddress, Camera, DisplayOptions, Representation, SELECTION,
        confidence_color, element_color, residue_color,
    };
    use cargogene_structure::{Atom, Chain, Residue, ResidueMap, Scene};

    fn options() -> DisplayOptions {
        DisplayOptions {
            camera: Camera::default(),
            representation: Representation::Cartoon,
            selected_chain: None,
            selection: None,
            selected_atom: None,
            measurement: None,
            ligands: true,
            water: false,
            confidence: false,
        }
    }

    fn ligand(count: usize) -> Residue {
        Residue {
            name: "LIG".to_owned(),
            author_number: 1,
            insertion: None,
            sequence_offset: None,
            amino_acid: None,
            secondary: None,
            plddt: Some(87.0),
            is_water: false,
            is_ligand: true,
            atoms: (0..count)
                .map(|_| Atom {
                    name: "C1".to_owned(),
                    element: "C".to_owned(),
                    position: [0.0; 3],
                    occupancy: 1.0,
                    b_factor: None,
                })
                .collect(),
        }
    }

    #[test]
    fn trace_views_apply_the_visible_atom_limit_to_ligands() {
        let scene = Scene {
            chains: vec![Chain {
                label: "A".into(),
                author: "A".into(),
                instance: "A".into(),
                sequence: Vec::new(),
                declared_sequence: false,
                residues: vec![ligand(ATOM_DISPLAY_LIMIT + 1)],
            }],
        };
        let mut options = options();
        assert!(options.atoms_exceed_limit(&scene));
        options.representation = Representation::Backbone;
        assert!(options.atoms_exceed_limit(&scene));
        options.ligands = false;
        assert!(!options.atoms_exceed_limit(&scene));
    }

    #[test]
    fn confidence_color_takes_priority_over_atom_element_color() {
        let scene = Scene { chains: Vec::new() };
        let map = ResidueMap::new(&scene, b"", None);
        let mut options = options();
        let address = AtomAddress {
            chain: 0,
            residue: 0,
            atom: 0,
        };
        let residue = ligand(0);
        let fallback = element_color("C");
        assert_eq!(
            residue_color(&map, &options, address, &residue, fallback),
            fallback
        );
        options.confidence = true;
        assert_eq!(
            residue_color(&map, &options, address, &residue, fallback),
            confidence_color(residue.plddt)
        );
        options.selected_atom = Some(address);
        assert_eq!(
            residue_color(&map, &options, address, &residue, fallback),
            SELECTION
        );
    }
}
