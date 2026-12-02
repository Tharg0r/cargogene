//! Local structure loading and residue mapping.

mod mapping;
mod metadata;
mod pae;
mod surface;

pub use mapping::ResidueMap;
pub use pae::{Pae, PaeError};
pub use surface::{Surface, SurfaceCancellation, SurfaceError, SurfaceFilter, SurfaceSample};

use mmcif_model::{AltlocPolicy, ChainRef, EntityKind, Model, Polymer, PolymerType};
use std::{
    fs::File,
    io::{self, Read},
    path::Path,
    sync::atomic::{AtomicBool, Ordering},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Format {
    Pdb,
    Mmcif,
}

impl Format {
    pub fn from_path(path: &Path) -> Option<Self> {
        let ext = path.extension()?.to_str()?;
        if ["cif", "mmcif"]
            .iter()
            .any(|item| ext.eq_ignore_ascii_case(item))
        {
            Some(Self::Mmcif)
        } else if ["pdb", "ent"]
            .iter()
            .any(|item| ext.eq_ignore_ascii_case(item))
        {
            Some(Self::Pdb)
        } else {
            None
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConfidenceSource {
    None,
    AlphaFold,
}

#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub coordinate_bytes: usize,
    pub atoms: usize,
    pub pae_bytes: usize,
    pub pae_residues: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            coordinate_bytes: 32 * 1024 * 1024,
            atoms: 250_000,
            pae_bytes: 64 * 1024 * 1024,
            pae_residues: 4096,
        }
    }
}

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{0}")]
    Io(#[from] io::Error),
    #[error("{0}")]
    Utf8(#[from] std::str::Utf8Error),
    #[error("{0}")]
    Model(#[from] mmcif_model::ReadError),
    #[error("{0}")]
    Assembly(#[from] mmcif_model::AssemblyError),
    #[error("{0}")]
    Cif(#[from] mmcif_cif::ParseError),
    #[error("The structure has no atoms.")]
    Empty,
    #[error("The structure exceeds the {0} limit.")]
    Limit(&'static str),
    #[error("The selected model or assembly is missing.")]
    MissingModel,
    #[error("The structure operation was canceled.")]
    Canceled,
}

pub struct Structure {
    inner: mmcif_model::Structure,
    metadata: metadata::Metadata,
    confidence_source: ConfidenceSource,
    limits: Limits,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct ModelNumber(i32);

impl ModelNumber {
    pub fn get(self) -> i32 {
        self.0
    }
}

pub struct Scene {
    pub chains: Vec<Chain>,
}

pub struct Chain {
    pub label: String,
    pub author: String,
    pub instance: String,
    pub sequence: Vec<u8>,
    pub declared_sequence: bool,
    pub residues: Vec<Residue>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SecondaryStructure {
    Helix,
    Sheet,
}

pub struct Residue {
    pub name: String,
    pub author_number: i32,
    pub insertion: Option<char>,
    pub sequence_offset: Option<usize>,
    pub amino_acid: Option<u8>,
    pub secondary: Option<SecondaryStructure>,
    pub plddt: Option<f32>,
    pub is_water: bool,
    pub is_ligand: bool,
    pub atoms: Vec<Atom>,
}

pub struct Atom {
    pub name: String,
    pub element: String,
    pub position: [f64; 3],
    pub occupancy: f64,
    pub b_factor: Option<f64>,
}

impl Atom {
    pub fn distance(&self, other: &Self) -> f64 {
        distance(self.position, other.position)
    }
}

pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot((a[1] - b[1]).hypot(a[2] - b[2]))
}

impl Structure {
    pub fn open(
        path: &Path,
        format: Format,
        confidence_source: ConfidenceSource,
        limits: Limits,
        cancel: &AtomicBool,
    ) -> Result<Self, Error> {
        check_cancel(cancel)?;
        let mut bytes = Vec::new();
        File::open(path)?
            .take((limits.coordinate_bytes as u64).saturating_add(1))
            .read_to_end(&mut bytes)?;
        Self::parse(&bytes, format, confidence_source, limits, cancel)
    }

    pub fn parse(
        bytes: &[u8],
        format: Format,
        confidence_source: ConfidenceSource,
        limits: Limits,
        cancel: &AtomicBool,
    ) -> Result<Self, Error> {
        check_cancel(cancel)?;
        if bytes.len() > limits.coordinate_bytes {
            return Err(Error::Limit("file size"));
        }
        let text = std::str::from_utf8(bytes)?;
        let (inner, metadata) = match format {
            Format::Pdb => {
                let lines = text.lines();
                let is_atom =
                    |line: &&str| line.starts_with("ATOM  ") || line.starts_with("HETATM");
                if lines
                    .filter(is_atom)
                    .take(limits.atoms.saturating_add(1))
                    .count()
                    > limits.atoms
                {
                    return Err(Error::Limit("atom count"));
                }
                (
                    mmcif_model::parse_pdb(text)?,
                    metadata::Metadata::from_pdb(text),
                )
            }
            Format::Mmcif => {
                let document = mmcif_cif::Document::parse(text)?;
                let block = document
                    .block(0)
                    .ok_or(mmcif_model::ReadError::NoDataBlock)?;
                if block
                    .category("atom_site")
                    .is_some_and(|table| table.row_count() > limits.atoms)
                {
                    return Err(Error::Limit("atom count"));
                }
                (
                    mmcif_model::Structure::from_block(&block)?,
                    metadata::Metadata::from_mmcif(&block),
                )
            }
        };
        check_cancel(cancel)?;
        if inner.models().iter().all(|model| model.atom_count() == 0) {
            return Err(Error::Empty);
        }
        Ok(Self {
            inner,
            metadata,
            confidence_source,
            limits,
        })
    }

    pub fn entry_id(&self) -> Option<&str> {
        self.inner.entry_id()
    }

    pub fn model_numbers(&self) -> impl ExactSizeIterator<Item = ModelNumber> + '_ {
        self.inner
            .models()
            .iter()
            .map(|model| ModelNumber(model.number().get()))
    }

    pub fn assembly_ids(&self) -> impl ExactSizeIterator<Item = &str> + '_ {
        self.inner
            .assemblies()
            .iter()
            .map(|assembly| assembly.id().as_str())
    }

    /// Return the peptide sequences declared for each chain of a deposited model.
    pub fn deposited_peptides(&self, number: ModelNumber) -> Option<Vec<Vec<u8>>> {
        let model = self.inner.model(mmcif_model::ModelNumber::new(number.0))?;
        let sequences: Vec<_> = model
            .chains()
            .map(|chain| {
                let polymer = self.inner.entity(chain.entity()?.as_str())?.polymer()?;
                declared_peptide(polymer)
            })
            .collect::<Option<_>>()?;
        (!sequences.is_empty()).then_some(sequences)
    }

    pub fn scene(
        &self,
        number: ModelNumber,
        assembly: Option<&str>,
        cancel: &AtomicBool,
    ) -> Result<Scene, Error> {
        check_cancel(cancel)?;
        let source = self
            .inner
            .model(mmcif_model::ModelNumber::new(number.0))
            .ok_or(Error::MissingModel)?;
        let assembled;
        let model = if let Some(id) = assembly {
            self.check_assembly_size(source, id)?;
            assembled = self.inner.assemble(id, source)?;
            &assembled
        } else {
            source
        };
        check_cancel(cancel)?;
        let conformer;
        let model = if model.altlocs().iter().any(|alt| !alt.is_none()) {
            conformer = model.single_conformer(AltlocPolicy::HighestOccupancy);
            &conformer
        } else {
            model
        };
        let chains = model
            .chains()
            .map(|chain| self.chain(chain, number, cancel))
            .collect::<Result<_, _>>()?;
        if model.atom_count() == 0 {
            return Err(Error::Empty);
        }
        Ok(Scene { chains })
    }

    fn check_assembly_size(&self, model: &Model, id: &str) -> Result<(), Error> {
        let assembly = self.inner.assembly(id).ok_or(Error::MissingModel)?;
        let mut count = 0usize;
        for generator in assembly.generators() {
            let atoms = generator
                .asym_ids()
                .iter()
                .filter_map(|id| model.chain(id.as_str()))
                .map(|chain| chain.atom_count())
                .sum::<usize>();
            count = count.saturating_add(atoms.saturating_mul(generator.operators().len()));
            if count > self.limits.atoms {
                return Err(Error::Limit("assembly atom count"));
            }
        }
        Ok(())
    }

    fn chain(
        &self,
        chain: ChainRef<'_>,
        model: ModelNumber,
        cancel: &AtomicBool,
    ) -> Result<Chain, Error> {
        let entity = chain.entity().and_then(|id| self.inner.entity(id.as_str()));
        let polymer = entity.and_then(|entity| entity.polymer());
        let peptide = polymer.is_some_and(is_peptide);
        let label = chain.label_asym().as_str();
        let author = chain.auth_asym().as_str();
        let declared = polymer
            .and_then(declared_peptide)
            .or_else(|| self.metadata.pdb_sequence(author))
            .unwrap_or_default();
        let mut residues = Vec::with_capacity(chain.residue_count());
        let fallback_polymer =
            entity.is_none_or(|entity| matches!(entity.kind(), EntityKind::Polymer));
        for residue in chain.residues() {
            check_cancel(cancel)?;
            let name = residue.comp().as_str();
            let code = if peptide || fallback_polymer {
                amino_acid(name)
            } else {
                None
            };
            let sequence_offset = residue.label_seq().map(|value| value.get() as usize - 1);
            let confidence = self
                .metadata
                .plddt(model.0, label, sequence_offset)
                .or_else(|| {
                    if self.confidence_source != ConfidenceSource::AlphaFold {
                        return None;
                    }
                    let value = residue.atom("CA")?.b_factor()? as f32;
                    (0.0..=100.0).contains(&value).then_some(value)
                });
            let atoms = residue
                .atoms()
                .map(|atom| Atom {
                    name: atom.name().as_str().to_owned(),
                    element: atom.element().symbol().to_owned(),
                    position: atom.position(),
                    occupancy: atom.occupancy(),
                    b_factor: atom.b_factor(),
                })
                .filter(|atom| atom.position.iter().all(|position| position.abs() <= 1.0e8))
                .collect();
            let is_water = matches!(name, "HOH" | "WAT" | "DOD" | "H2O");
            residues.push(Residue {
                name: name.to_owned(),
                author_number: residue.auth_seq().get(),
                insertion: residue.ins_code().get(),
                sequence_offset: sequence_offset.filter(|_| code.is_some()),
                amino_acid: code,
                secondary: self.metadata.secondary(label, author, residue),
                plddt: confidence,
                is_water,
                is_ligand: code.is_none() && residue.is_hetero() && !is_water,
                atoms,
            });
        }
        let declared_sequence = !declared.is_empty();
        let sequence = if !declared_sequence {
            residues
                .iter()
                .filter_map(|residue| residue.amino_acid)
                .collect()
        } else {
            declared
        };
        Ok(Chain {
            label: label.to_owned(),
            author: author.to_owned(),
            instance: chain.instance_id().to_owned(),
            sequence,
            declared_sequence,
            residues,
        })
    }
}

fn is_peptide(polymer: &Polymer) -> bool {
    matches!(
        polymer.kind(),
        PolymerType::PeptideL | PolymerType::PeptideD
    )
}

fn declared_peptide(polymer: &Polymer) -> Option<Vec<u8>> {
    if !is_peptide(polymer) {
        return None;
    }
    if let Some(sequence) = polymer
        .canonical_sequence()
        .filter(|sequence| !sequence.is_empty())
    {
        return Some(sequence.as_bytes().to_vec());
    }
    let positions = polymer.sequence();
    if positions.is_empty()
        || positions
            .iter()
            .enumerate()
            .any(|(index, position)| position.seq().get() as usize != index + 1)
    {
        return None;
    }
    Some(
        positions
            .iter()
            .map(|position| match position.comps() {
                [component] => amino_acid(component.as_str()).unwrap_or(b'X'),
                _ => b'X',
            })
            .collect(),
    )
}

fn check_cancel(cancel: &AtomicBool) -> Result<(), Error> {
    if cancel.load(Ordering::Relaxed) {
        Err(Error::Canceled)
    } else {
        Ok(())
    }
}

pub(crate) fn amino_acid(name: &str) -> Option<u8> {
    Some(match name {
        "ALA" => b'A',
        "ARG" => b'R',
        "ASN" => b'N',
        "ASP" => b'D',
        "CYS" => b'C',
        "GLU" => b'E',
        "GLN" => b'Q',
        "GLY" => b'G',
        "HIS" => b'H',
        "ILE" => b'I',
        "LEU" => b'L',
        "LYS" => b'K',
        "MET" | "MSE" => b'M',
        "PHE" => b'F',
        "PRO" => b'P',
        "SER" => b'S',
        "THR" => b'T',
        "TRP" => b'W',
        "TYR" => b'Y',
        "VAL" => b'V',
        "SEC" => b'U',
        "PYL" => b'O',
        "ASX" => b'B',
        "GLX" => b'Z',
        "XLE" => b'J',
        "UNK" | "XAA" => b'X',
        _ => return None,
    })
}
