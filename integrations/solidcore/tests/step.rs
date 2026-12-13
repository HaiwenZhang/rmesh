use rmesh_cad::{inspect, sample, tessellate};
const STEP: &str = include_str!("fixtures/block.step");
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-7, "{x} != {y}")
}
#[test]
fn independent_block_to_mesh() {
    let input = inspect(STEP).unwrap();
    let part = input.single().unwrap();
    let b = &part.solid.brep;
    assert_eq!(
        (
            b.vertices.len(),
            b.edges.len(),
            b.faces.len(),
            b.shells.len()
        ),
        (8, 12, 6, 1)
    );
    let skin = tessellate(part, 0.1, None).unwrap();
    assert_eq!((skin.points.len(), skin.triangles.len()), (8, 12));
    let surface = skin.surface().unwrap();
    let reread = rmesh_io::read_surface(&skin.obj()).unwrap();
    assert_eq!(surface.markers(), reread.markers());
    let volume = surface.generate(64).unwrap();
    near(
        rmesh_quality::inspect(&volume.mesh).unwrap().total_measure,
        6000.,
    );
    let mut areas = std::collections::BTreeMap::new();
    for (t, &tag) in &volume.markers {
        let v = t.map(|i| volume.mesh.points()[i]);
        let s = rmesh_geometry::area_vector(&v).unwrap();
        *areas.entry(tag).or_insert(0.) += rmesh_geometry::distance2(s, [0.; 3]).sqrt();
    }
    assert_eq!(
        areas.keys().copied().collect::<Vec<_>>(),
        [43, 70, 89, 104, 119, 130]
    );
    near(areas.values().sum(), 2200.);
    let mut bytes = Vec::new();
    rmesh_io::volume_msh(&volume, &mut bytes).unwrap();
    assert_eq!(rmesh_io::read_msh::<4>(&bytes).unwrap(), volume.mesh);
}
#[test]
fn known_units() {
    let inch=STEP.replace("#133=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));",
 "#133=(CONVERSION_BASED_UNIT('INCH',#139)LENGTH_UNIT()NAMED_UNIT(#140));\n#138=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n#139=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#138);\n#140=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);");
    let model = inspect(&inch).unwrap();
    let part = model.single().unwrap();
    near(part.mm_per_unit, 25.4);
    near(part.bounds.1[0], 254.);
}
#[test]
fn reject_missing_units() {
    let s = STEP.replace("#133,#134,#135", "#134,#135");
    assert!(inspect(&s).unwrap().single().is_err());
}
#[test]
fn cannot_silently_drop_a_part() {
    let bad = STEP.replace("\r\n", "\n").replace(
        "ENDSEC;\nEND-ISO",
        "\n#144=MANIFOLD_SOLID_BREP('bad',#9999);\nENDSEC;\nEND-ISO",
    );
    let model = inspect(&bad).unwrap();
    assert_eq!(model.parts.len(), 1);
    assert!(model.errors.iter().any(|m| m.contains("144")));
    assert!(model.single().is_err());
}
#[test]
fn upstream_block_and_cylinder() {
    std::thread::Builder::new()
        .stack_size(32 << 20)
        .spawn(|| {
            for kind in ["block", "cylinder"] {
                let text = sample(kind).unwrap();
                let m = inspect(&text).unwrap();
                let part = m.single().unwrap();
                let skin = tessellate(part, 0.25, None).unwrap();
                skin.surface().unwrap();
                assert!(skin.triangles.len() >= 12);
            }
        })
        .unwrap()
        .join()
        .unwrap();
}
#[test]
fn duplicate_ids_rejected() {
    assert!(inspect(&STEP.replace("#1=CARTESIAN_POINT", "#2=CARTESIAN_POINT")).is_err())
}
#[test]
fn quality_gate_and_output_protection() {
    let dir = std::env::temp_dir().join(format!("rmesh-cad-test-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let run = |q: &str| {
        std::process::Command::new(env!("CARGO_BIN_EXE_rmesh-cad"))
            .current_dir(&dir)
            .args([
                "volume",
                concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/block.step"),
                "a.msh",
                "--faces",
                "a.csv",
                "--min-quality",
                q,
            ])
            .output()
            .unwrap()
    };
    assert!(!run("0.9").status.success());
    assert!(!dir.join("a.msh").exists() && !dir.join("a.csv").exists());
    let ok = run("0.1");
    assert!(ok.status.success(), "{:?}", ok);
    assert!(!run("0.1").status.success());
    let bytes = std::fs::read(dir.join("a.msh")).unwrap();
    let doc = rmesh_io::MshDocument::read(&bytes, 3).unwrap();
    assert_eq!(doc.tags().names.len(), 7);
    let csv = std::fs::read_to_string(dir.join("a.csv")).unwrap();
    assert!(csv.lines().any(|l| l.ends_with(",43")));
    for f in ["a.csv", "a.msh"] {
        std::fs::remove_file(dir.join(f)).unwrap()
    }
    std::fs::remove_dir(dir).unwrap();
}
#[test]
fn two_bodies_are_not_treated_as_one() {
    let text = STEP
        .replace(
            "#137=ADVANCED",
            "#145=MANIFOLD_SOLID_BREP('second',#131);\n#137=ADVANCED",
        )
        .replace("(#132),#136", "(#132,#145),#136");
    let i = inspect(&text).unwrap();
    assert_eq!(i.parts.len(), 2);
    assert!(i.single().is_err());
}

#[test]
fn cylinder_rejects_unresolved_slivers_then_preserves_cad_faces() {
    use std::collections::BTreeMap;
    let tmp = std::env::temp_dir().join(format!("rmesh-cad-cylinder-{}", std::process::id()));
    std::fs::create_dir(&tmp).unwrap();
    let call = |extra: &[&str]| {
        std::process::Command::new(env!("CARGO_BIN_EXE_rmesh-cad"))
            .current_dir(&tmp)
            .args([
                "volume",
                concat!(env!("CARGO_MANIFEST_DIR"), "/examples/cylinder.step"),
                "result.msh",
                "--chord",
                "0.25",
                "--size",
                "6",
                "--faces",
                "result.csv",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    let rejected = call(&["--flip-passes", "0"]);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("minimum mean ratio"));
    let inaccurate = call(&["--max-volume-error", "0.001"]);
    assert!(String::from_utf8_lossy(&inaccurate.stderr).contains("relative volume error"));
    assert!(!tmp.join("result.msh").exists() && !tmp.join("result.csv").exists());
    let result = call(&[]);
    assert!(result.status.success(), "{result:?}");
    let data = std::fs::read(tmp.join("result.msh")).unwrap();
    let m = rmesh_io::MshDocument::read(&data, 3).unwrap();
    assert!(m.mesh().report().min_quality >= 1e-6);
    let tags: BTreeMap<_, _> = m
        .tags()
        .elements
        .iter()
        .filter(|e| e.kind == 2)
        .map(|e| {
            let mut ids = e.nodes.clone();
            ids.sort_unstable();
            (ids, e.tags[0] as u32)
        })
        .collect();
    let baseline = rmesh_io::read_surface(include_str!("../examples/cylinder.obj")).unwrap();
    assert_eq!(tags.len(), baseline.markers().len());
    for (tri, id) in baseline.markers() {
        assert_eq!(tags.get(tri.as_slice()), Some(id))
    }
    for f in ["result.msh", "result.csv"] {
        std::fs::remove_file(tmp.join(f)).unwrap()
    }
    std::fs::remove_dir(tmp).unwrap();
}
