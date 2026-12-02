use cargogene_structure::{
    ConfidenceSource, Error, Format, Limits, ResidueMap, SecondaryStructure, Structure,
};
use std::sync::atomic::AtomicBool;

const MMCIF: &str = "\
data_demo
_entry.id DEMO
loop_
_entity.id
_entity.type
1 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 'polypeptide(L)' GAS
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
1 2 ALA
1 3 SER
loop_
_struct_conf.conf_type_id
_struct_conf.beg_label_asym_id
_struct_conf.beg_label_seq_id
_struct_conf.end_label_asym_id
_struct_conf.end_label_seq_id
HELX_P AA 1 AA 3
loop_
_ma_qa_metric.id
_ma_qa_metric.name
_ma_qa_metric.type
1 pLDDT pLDDT
loop_
_ma_qa_metric_local.model_id
_ma_qa_metric_local.label_asym_id
_ma_qa_metric_local.label_seq_id
_ma_qa_metric_local.metric_id
_ma_qa_metric_local.metric_value
1 AA 3 1 92.4
loop_
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_comp_id
_atom_site.label_atom_id
_atom_site.type_symbol
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
AA A GLY CA C 1 1 -2 ? 0.0 0.0 0.0 18.1 1
AA A SER CA C 1 3 42 A 4.0 0.0 0.0 21.3 1
AA A GLY CA C 1 1 -2 ? 0.0 0.0 0.0 18.1 2
AA A SER CA C 1 3 42 A 9.0 0.0 0.0 77.0 2
";

#[test]
fn keeps_author_and_label_positions_separate() {
    let cancel = AtomicBool::new(false);
    let structure = Structure::parse(
        MMCIF.as_bytes(),
        Format::Mmcif,
        ConfidenceSource::None,
        Limits::default(),
        &cancel,
    )
    .unwrap();
    let models: Vec<_> = structure.model_numbers().collect();
    assert_eq!(models.len(), 2);
    let model = structure.scene(models[0], None, &cancel).unwrap();
    let chain = &model.chains[0];
    assert_eq!(chain.label, "AA");
    assert_eq!(chain.author, "A");
    assert_eq!(chain.sequence, b"GAS");
    assert_eq!(chain.residues.len(), 2);
    assert_eq!(chain.residues[0].author_number, -2);
    assert_eq!(chain.residues[1].sequence_offset, Some(2));
    assert_eq!(chain.residues[1].author_number, 42);
    assert_eq!(chain.residues[1].insertion, Some('A'));
    assert_eq!(chain.residues[1].secondary, Some(SecondaryStructure::Helix));
    assert_eq!(chain.residues[1].plddt, Some(92.4));
    assert_eq!(chain.residues[0].plddt, None);

    let map = ResidueMap::new(&model, b"MGASK", None);
    assert_eq!(map.sequence_offset(0, 0), Some(1));
    assert_eq!(map.sequence_offset(0, 1), Some(3));
    assert_eq!(map.coverage(None), 2);
    let ambiguous = ResidueMap::new(&model, b"GASNGAS", None);
    assert_eq!(ambiguous.coverage(None), 0);
    let verified = ResidueMap::new(&model, b"GASNGAS", Some(4..7));
    assert_eq!(verified.sequence_offset(0, 1), Some(6));

    let second_model = structure.scene(models[1], None, &cancel).unwrap();
    let first = &second_model.chains[0].residues[0].atoms[0];
    let second = &second_model.chains[0].residues[1].atoms[0];
    assert_eq!(first.distance(second), 9.0);
}

#[test]
fn reports_limits_and_cancellation() {
    let limited = Limits {
        atoms: 2,
        ..Limits::default()
    };
    let cancel = AtomicBool::new(false);
    assert!(matches!(
        Structure::parse(
            MMCIF.as_bytes(),
            Format::Mmcif,
            ConfidenceSource::None,
            limited,
            &cancel
        ),
        Err(Error::Limit("atom count"))
    ));
    let cancel = AtomicBool::new(true);
    assert!(matches!(
        Structure::parse(
            MMCIF.as_bytes(),
            Format::Mmcif,
            ConfidenceSource::None,
            Limits::default(),
            &cancel
        ),
        Err(Error::Canceled)
    ));
}

#[test]
fn samples_the_surface_at_the_probe_radius() {
    use cargogene_structure::{Surface, SurfaceCancellation, SurfaceFilter};

    let cancel = AtomicBool::new(false);
    let structure = Structure::parse(
        MMCIF.as_bytes(),
        Format::Mmcif,
        ConfidenceSource::None,
        Limits::default(),
        &cancel,
    )
    .unwrap();
    let model = structure.model_numbers().next().unwrap();
    let mut scene = structure.scene(model, None, &cancel).unwrap();
    let filters = SurfaceFilter {
        chain: None,
        ligands: true,
        water: false,
    };
    let together = Surface::from_scene(&scene, filters, SurfaceCancellation::new()).unwrap();
    scene.chains[0].residues.truncate(1);
    let alone = Surface::from_scene(&scene, filters, SurfaceCancellation::new()).unwrap();
    assert!(together.points.len() < alone.points.len() * 2);
    assert!(together.points.len() > alone.points.len());
    assert!(alone.points.iter().all(|point| {
        let [x, y, z] = point.position;
        (x.hypot(y.hypot(z)) - 3.1).abs() < 0.0001
    }));
    assert!(alone.radius_model.to_ascii_lowercase().contains("bondi"));
}
