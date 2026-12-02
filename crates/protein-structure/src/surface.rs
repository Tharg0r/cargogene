//! Solvent-accessible surface points for the visible atoms.

use crate::Scene;
use molframe_chem::{RadiusSource, TableRequest, TableStore};
use molframe_core::{Element, ExecutionContext, MemoryBudget};
use std::fmt;

pub use molframe_core::CancellationToken as SurfaceCancellation;

#[derive(Clone, Copy)]
pub struct SurfaceFilter {
    pub chain: Option<usize>,
    pub ligands: bool,
    pub water: bool,
}

pub struct SurfaceSample {
    pub chain: usize,
    pub residue: usize,
    pub atom: usize,
    pub position: [f32; 3],
    pub normal: [f32; 3],
}

pub struct Surface {
    pub points: Vec<SurfaceSample>,
    pub radius_model: String,
}

#[derive(Debug)]
pub struct SurfaceError(String);

impl fmt::Display for SurfaceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(formatter)
    }
}

impl std::error::Error for SurfaceError {}

const ATOM_BUDGET: usize = 14_000;
const SAMPLE_BUDGET: usize = 24_000;
const SAMPLES_PER_ATOM: u16 = 48;
const PROBE_RADIUS: f32 = 1.4;

impl Surface {
    pub fn from_scene(
        scene: &Scene,
        filters: SurfaceFilter,
        cancel: SurfaceCancellation,
    ) -> Result<Self, SurfaceError> {
        let source = RadiusSource::resolve(&TableRequest::named("bondi"), &TableStore::global())
            .map_err(failure)?;
        let mut positions = Vec::new();
        let mut radii = Vec::new();
        let mut keys = Vec::new();
        for (chain, group) in scene.chains.iter().enumerate() {
            if filters.chain.is_some_and(|selected| selected != chain) {
                continue;
            }
            for (residue, item) in group.residues.iter().enumerate() {
                cancel.check().map_err(failure)?;
                if (item.is_water && !filters.water) || (item.is_ligand && !filters.ligands) {
                    continue;
                }
                for (index, atom) in item.atoms.iter().enumerate() {
                    if matches!(atom.element.as_str(), "H" | "D") {
                        continue;
                    }
                    if positions.len() >= ATOM_BUDGET {
                        return Err(SurfaceError(
                            "Select a chain to calculate its surface.".to_owned(),
                        ));
                    }
                    let radius = Element::from_symbol(&atom.element)
                        .and_then(|element| source.radius(element));
                    let Some(radius) = radius else {
                        return Err(SurfaceError(format!(
                            "The radius table has no entry for {}. Select a chain or hide ligands to calculate its surface.",
                            atom.element
                        )));
                    };
                    positions.push(atom.position.map(|value| value as f32));
                    radii.push(radius);
                    keys.push((chain, residue, index));
                }
            }
        }
        if positions.is_empty() {
            return Err(SurfaceError(
                "No visible heavy atoms are available for the surface.".to_owned(),
            ));
        }
        let memory = MemoryBudget::new(64 * 1024 * 1024).map_err(failure)?;
        let execution = ExecutionContext::builder()
            .worker_budget(2)
            .memory_budget(memory)
            .cancellation(cancel)
            .build()
            .map_err(failure)?;
        let samples = molframe_surface::surface_points(
            &positions,
            &radii,
            PROBE_RADIUS,
            SAMPLES_PER_ATOM,
            &execution,
        )
        .map_err(failure)?;
        let stride = samples.len().div_ceil(SAMPLE_BUDGET).max(1);
        let points = samples
            .into_iter()
            .step_by(stride)
            .map(|point| {
                let (chain, residue, atom) = keys[point.atom];
                SurfaceSample {
                    chain,
                    residue,
                    atom,
                    position: point.position,
                    normal: point.normal,
                }
            })
            .collect();
        let identity = source.identity();
        Ok(Self {
            points,
            radius_model: format!("{} {}", identity.name, identity.version),
        })
    }
}

fn failure(error: impl fmt::Display) -> SurfaceError {
    SurfaceError(format!("Cannot calculate the surface. {error}"))
}
