use rmesh_geometry::{area_vector, distance2, signed_measure};
use rmesh_io::model::Model;
use std::collections::{BTreeMap, BTreeSet};
use std::process::Command;
const CYL: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/examples/cylinder.step");
const PAIR: &str = include_str!("../examples/assembly.step");
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-8, "{x} != {y}")
}
fn check_pair(m: &Model) {
    let mut volumes = BTreeMap::<_, f64>::new();
    let mut interface = 0.;
    let mut faces = BTreeMap::<Vec<usize>, Vec<usize>>::new();
    for e in m.elements.values().filter(|e| e.kind == 4) {
        let p: Vec<_> = e.nodes.iter().map(|i| m.nodes[i].xyz).collect();
        let v = signed_measure(&p).unwrap();
        assert!(v > 0.);
        *volumes.entry(e.entity.1).or_default() += v;
        for i in 0..4 {
            let mut f = e.nodes.clone();
            f.remove(i);
            f.sort_unstable();
            faces.entry(f).or_default().push(e.entity.1)
        }
    }
    for e in m.elements.values().filter(|e| e.kind == 2) {
        let mut f = e.nodes.clone();
        f.sort_unstable();
        let owners = &faces[&f];
        if m.entities[&e.entity].groups.len() == 2 {
            assert_eq!(owners.len(), 2);
            assert_ne!(owners[0], owners[1]);
            assert!(m.entities[&(3, 1)].boundary.contains(&(e.entity.1 as i64)));
            assert!(m.entities[&(3, 2)].boundary.contains(&-(e.entity.1 as i64)));
            let p: Vec<_> = e.nodes.iter().map(|i| m.nodes[i].xyz).collect();
            assert!(p.iter().all(|x| x[0] == 1.));
            interface += distance2(area_vector(&p).unwrap(), [0.; 3]).sqrt();
        } else {
            assert_eq!(owners.len(), 1)
        }
    }
    near(interface, 1.);
    assert_eq!(volumes.len(), 2);
    near(volumes[&1], 1.);
    near(volumes[&2], 1.);
    assert!(m.names[&(3, 1)].contains("steel"));
    assert!(m.names[&(3, 2)].contains("copper"));
}
fn worker(f: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(32 << 20)
        .spawn(f)
        .unwrap()
        .join()
        .unwrap()
}
#[test]
fn assembled_regions_and_41_roundtrip() {
    worker(|| {
        let m = rmesh_cad::assembly::mesh(PAIR, 0.1, None, 32).unwrap();
        check_pair(&m);
        let mut bytes = vec![];
        m.write41(&mut bytes).unwrap();
        let read = Model::read41(std::str::from_utf8(&bytes).unwrap()).unwrap();
        assert_eq!(m, read);
        check_pair(&read);
        let mut high = read.quadratic().unwrap().0;
        assert_eq!(high.names, m.names);
        for e in high.elements.values_mut() {
            assert!(e.kind == 9 || e.kind == 11)
        }
    })
}
#[test]
fn placement_failures_and_rotations() {
    worker(|| {
        let bad = PAIR.replace("#13,#16);", "#13,#13);");
        assert!(rmesh_cad::assembly::mesh(&bad, 0.1, None, 12).is_err());
        let rotated=PAIR.replace("#16=AXIS2_PLACEMENT_3D('',#15,#12,#11);","#998=CARTESIAN_POINT('',(2.0,0.0,0.0));\n#999=DIRECTION('',(0.0,1.0,0.0));\n#16=AXIS2_PLACEMENT_3D('',#998,#12,#999);");
        check_pair(&rmesh_cad::assembly::mesh(&rotated, 0.1, None, 32).unwrap());
    })
}
#[test]
fn curvature_and_ball_fields() {
    worker(|| {
        let input = rmesh_cad::inspect(include_str!("../examples/cylinder.step")).unwrap();
        let p = input.single().unwrap();
        let field = rmesh_cad::geometry::Sizing::new(p, 6., vec![[5., 0., 10., 2., 1.]], Some(25.))
            .unwrap();
        near(field.at([5., 0., 10.]), 1.);
        assert!(!field.samples.is_empty());
        let old = rmesh_cad::tessellate(p, 0.25, Some(6.)).unwrap();
        let new = rmesh_cad::tessellate_sized(p, 0.25, Some(6.), Some(&field)).unwrap();
        assert!(new.triangles.len() > old.triangles.len());
        new.surface().unwrap();
    })
}
fn run(name: &str, args: &[&str]) -> (bool, Vec<u8>, String) {
    let path = std::env::temp_dir().join(format!("rmesh-cad-{}-{name}.msh", std::process::id()));
    let out = Command::new(env!("CARGO_BIN_EXE_rmesh-cad"))
        .args(["volume", CYL])
        .arg(&path)
        .args(args)
        .output()
        .unwrap();
    let bytes = std::fs::read(&path).unwrap_or_default();
    if path.exists() {
        std::fs::remove_file(path).unwrap()
    }
    (
        out.status.success(),
        bytes,
        format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        ),
    )
}
#[test]
fn projected_tet10_cylinder() {
    let (ok, bytes, log) = run(
        "high",
        &[
            "--size",
            "6",
            "--chord",
            "0.25",
            "--max-volume",
            "15",
            "--order2",
            "--project",
            "--flip-target",
            "0.45",
            "--max-volume-error",
            "0.0001",
        ],
    );
    assert!(ok, "{log}");
    let m = Model::read41(std::str::from_utf8(&bytes).unwrap()).unwrap();
    let mut sum = 0.;
    for e in m.elements.values() {
        if e.kind == 11 {
            let v = std::array::from_fn(|i| m.nodes[&e.nodes[i]].xyz);
            sum += rmesh_quality::tet10_measure(v).unwrap().0;
        }
        if e.kind == 9 && e.entity.1 == 74 {
            for i in &e.nodes[3..] {
                let [x, y, _] = m.nodes[i].xyz;
                near(x.hypot(y), 5.)
            }
        }
    }
    assert!((sum / (500. * std::f64::consts::PI) - 1.).abs() < 1e-4);
}
#[test]
fn inconclusive_jacobian_not_exported() {
    let (ok, bytes, log) = run(
        "reject",
        &[
            "--size",
            "6",
            "--chord",
            "0.25",
            "--max-volume",
            "15",
            "--order2",
            "--project",
        ],
    );
    assert!(!ok && bytes.is_empty() && log.contains("Jacobian"), "{log}")
}
#[test]
fn interior_repair_cylinder() {
    let (ok, bytes, log) = run(
        "fine",
        &[
            "--chord",
            "0.01",
            "--size",
            "6",
            "--max-volume",
            "4",
            "--budget",
            "60",
            "--min-quality",
            "0.1",
            "--flip-target",
            "0.1",
            "--max-volume-error",
            "0.005",
            "--repair",
            "128",
            "--dihedral",
            "8",
            "--min-dihedral",
            "8",
        ],
    );
    assert!(ok, "{log}");
    let m = rmesh_io::MshDocument::read(&bytes, 3).unwrap();
    let old =
        rmesh_io::MshDocument::read(include_bytes!("../examples/cylinder-fine.msh"), 3).unwrap();
    let surface = |m: &rmesh_io::MshDocument| {
        m.tags()
            .elements
            .iter()
            .filter(|e| e.kind == 2)
            .map(|e| {
                let mut v = e.nodes.clone();
                let k = v.iter().enumerate().min_by_key(|p| p.1).unwrap().0;
                v.rotate_left(k);
                (v, e.tags.clone())
            })
            .collect::<BTreeSet<_>>()
    };
    assert_eq!(surface(&old), surface(&m));
    for (f, _) in surface(&old) {
        for i in f {
            assert_eq!(m.mesh().points()[i], old.mesh().points()[i]);
        }
    }
    assert!(m.mesh().report().min_quality >= 0.1);
    let mesh = rmesh_io::read_msh::<4>(&bytes).unwrap();
    assert_eq!(rmesh_quality::angle_violations(&mesh, 8.).unwrap(), 0);
    assert!(mesh.points().len() <= 2256 + 60 + 128);
    near(
        m.mesh().report().total_measure,
        old.mesh().report().total_measure,
    );
    for q in m.mesh().metrics() {
        assert!(q.measure <= 4.0000000001)
    }
}

#[test]
fn hex_and_quadratic_retain_both_interface_groups() {
    worker(|| {
        let m = rmesh_cad::assembly::mesh(PAIR, 0.1, None, 32).unwrap();
        let key = *m
            .entities
            .iter()
            .find(|(_, e)| e.groups.len() == 2)
            .unwrap()
            .0;
        let interfaces = m.elements.values().filter(|e| e.entity == key).count();
        let hex = m.hexify().unwrap();
        assert_eq!(hex.names, m.names);
        assert_eq!(hex.entities[&key].groups, m.entities[&key].groups);
        assert_eq!(
            hex.elements.values().filter(|e| e.entity == key).count(),
            3 * interfaces
        );
        near(hex.linear(3).unwrap().report().total_measure, 2.);
        let (high, _) = m.quadratic().unwrap();
        assert_eq!(high.entities[&key].groups, m.entities[&key].groups);
    })
}
