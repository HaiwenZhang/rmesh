use rmesh_cdt::volume::{Site, Volume};
use rmesh_geometry::{centroid, distance2, signed_measure};
use rmesh_io::read_surface;
use rmesh_predicates::insphere;
use rmesh_refine::adaptive::{by_volume, radius_edge, refine};
const BOX: &str = include_str!("../examples/box.obj");
const CAVITY: &str = include_str!("../examples/cavity.obj");
const CONCAVE: &str = include_str!("../examples/concave.obj");
const FACING: &str = include_str!("../examples/facing.obj");
fn check(v: &Volume, expected: f64) {
    let m = &v.mesh;
    let r = rmesh_quality::inspect(m).unwrap();
    assert!((r.total_measure - expected).abs() < 1e-10);
    assert_eq!(r.boundary_faces, v.markers.len());
    for t in m.cells() {
        let [a, b, c, d] = m.vertices(t);
        for (i, &q) in m.points().iter().enumerate() {
            if !t.contains(&i) {
                assert!(
                    insphere(a, b, c, d, q) <= 0.,
                    "nonempty sphere at {t:?} {i}"
                )
            }
        }
    }
}
#[test]
fn carved_l_shape() {
    let s = read_surface(CONCAVE).unwrap();
    let v = s.generate(30).unwrap();
    check(&v, 3.);
    assert!(v.stats.edge_splits > 0);
    for t in v.mesh.cells() {
        let [x, y, _] = centroid(&v.mesh.vertices(t)).unwrap();
        assert!(x < 1. || y < 1.)
    }
}
#[test]
fn cavity_is_void() {
    let s = read_surface(CAVITY).unwrap();
    let v = s.generate(30).unwrap();
    check(&v, 0.875);
    for t in v.mesh.cells() {
        let p = centroid(&v.mesh.vertices(t)).unwrap();
        assert!(!p.iter().all(|x| (0.25..0.75).contains(x)));
    }
    assert!(v.markers.values().any(|&x| x == 40));
}
#[test]
fn disjoint_shells_require_face_recovery() {
    let s = read_surface(FACING).unwrap();
    let v = s.generate(30).unwrap();
    check(&v, 0.625);
    assert!(v.stats.face_splits > 0);
    assert_eq!(s.points().len() + v.stats.added(), v.mesh.points().len());
    for t in v.mesh.cells() {
        let z = v.mesh.vertices(t).map(|p| p[2]);
        assert!(z.iter().all(|&x| x >= 0.) || z.iter().all(|&x| x <= -0.25))
    }
}
#[test]
fn global_refinement() {
    let s = read_surface(BOX).unwrap();
    let v = by_volume(&s, 60, |_| 0.02).unwrap();
    check(&v, 1.);
    assert!(v.stats.adaptive > 0);
    assert!(
        v.mesh
            .cells()
            .iter()
            .all(|c| signed_measure(&v.mesh.vertices(c)).unwrap() <= 0.0200000001)
    );
}
#[test]
fn localized_refinement() {
    let s = read_surface(BOX).unwrap();
    let local = |p| distance2(p, [0.2; 3]) <= 0.55 * 0.55;
    let v = by_volume(&s, 60, |p| if local(p) { 0.01 } else { 1. }).unwrap();
    let mut fine = 0;
    let mut coarse = 0;
    for t in v.mesh.cells() {
        let c = v.mesh.vertices(t);
        let measure = signed_measure(&c).unwrap();
        if local(centroid(&c).unwrap()) {
            assert!(measure <= 0.0100000001);
            fine += 1
        } else if measure > 0.01 {
            coarse += 1
        }
    }
    assert!(fine > 0 && coarse > 0);
    check(&v, 1.);
}
#[test]
fn radius_edge_limit() {
    let s = read_surface(CAVITY).unwrap();
    let v = refine(&s, 50, Some(1.5), |_| 1.).unwrap();
    assert!(v.stats.adaptive > 0);
    for c in v.mesh.cells() {
        assert!(radius_edge(v.mesh.vertices(c)) <= 1.50000001)
    }
    check(&v, 0.875);
}
#[test]
fn reject_invalid_geometry() {
    assert!(read_surface(&BOX.replace("f 1 2 3", "")).is_err());
    assert!(read_surface(&format!("{BOX}\nf 3 1 2")).is_err());
    assert!(read_surface(&BOX.replace("g 10", "g 0")).is_err());
    assert!(
        read_surface(&BOX.replace("v 1 1 1", "v 0.5 0.5 -1"))
            .unwrap_err()
            .to_string()
            .contains("intersecting")
    );
    assert!(read_surface(&BOX.replace("f 1 2 3", "f 0 1 2")).is_err());
}
#[test]
fn budgets_and_bad_limits() {
    let s = read_surface(BOX).unwrap();
    assert!(s.generate(0).unwrap_err().contains("boundary recovery"));
    assert!(
        by_volume(&s, 4, |_| 0.001)
            .unwrap_err()
            .contains("adaptive")
    );
    assert!(by_volume(&s, 20, |_| f64::NAN).is_err());
    assert!(refine(&s, 30, Some(0.4), |_| 1.).is_err());
    assert!(
        s.generate_with(30, |_| Ok(Some(Site::Interior([5.; 3]))))
            .is_err()
    );
}
#[test]
fn tagged_msh_and_fvm() {
    let s = read_surface(CAVITY).unwrap();
    let v = s.generate(32).unwrap();
    let mut data = Vec::new();
    rmesh_io::volume_msh(&v, &mut data).unwrap();
    assert_eq!(rmesh_io::read_msh::<4>(&data).unwrap(), v.mesh);
    let text = String::from_utf8(data).unwrap();
    assert!(text.contains("2 40 \"patch_40\""));
    let mut data = Vec::new();
    rmesh_io::volume_csv(&v, &mut data).unwrap();
    let csv = String::from_utf8(data).unwrap();
    assert!(csv.starts_with("owner,neighbour,nodes,sx,sy,sz,patch"));
    let mut area = 0.;
    for row in csv.lines().filter(|l| l.ends_with(",40")) {
        let cols: Vec<_> = row.split(',').collect();
        assert_eq!(cols[1], "");
        let vec: [f64; 3] = std::array::from_fn(|i| cols[3 + i].parse().unwrap());
        area += distance2(vec, [0.; 3]).sqrt();
    }
    assert!((area - 1.5).abs() < 1e-10);
}
#[test]
fn cli_budget_failure_preserves_existing_output() {
    let p = std::env::temp_dir().join(format!("rmesh-cdt3-{}.msh", std::process::id()));
    std::fs::write(&p, "original").unwrap();
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_rmesh"))
        .args([
            "cdt3",
            concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples/box.obj"),
        ])
        .arg(&p)
        .args(["--budget", "0"])
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert_eq!(std::fs::read_to_string(&p).unwrap(), "original");
    std::fs::remove_file(p).unwrap();
}
#[test]
fn msh_document_preserves_groups_ids_and_membership() {
    use rmesh_io::MshDocument;
    let source = include_bytes!("../examples/generated/cavity.msh");
    let doc = MshDocument::read(source, 3).unwrap();
    assert_eq!(doc.tags().names.len(), 5);
    assert_eq!(doc.tags().names[&(2, 40)], "patch_40");
    assert_eq!(doc.tags().names[&(3, 1)], "domain");
    let mut bytes = Vec::new();
    doc.write(&mut bytes).unwrap();
    let saved = MshDocument::read(&bytes, 3).unwrap();
    assert_eq!(doc.tags(), saved.tags());
    assert_eq!(doc.mesh().points(), saved.mesh().points());
    assert_eq!(doc.mesh().cells(), saved.mesh().cells());
    let area: f64 = saved
        .tags()
        .elements
        .iter()
        .filter(|e| e.kind == 2 && e.tags[0] == 40)
        .map(|e| {
            let p: Vec<_> = e.nodes.iter().map(|&j| saved.mesh().points()[j]).collect();
            distance2(rmesh_geometry::area_vector(&p).unwrap(), [0.; 3]).sqrt()
        })
        .sum();
    assert!((area - 1.5).abs() < 1e-10);
}
#[test]
fn sparse_msh_names_with_spaces_and_negative_tags() {
    use rmesh_io::MshDocument;
    let s = r#"$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
2
1 7 "left wall"
2 7 "fluid"
$EndPhysicalNames
$Nodes
3
42 0 0 0
12 1 0 0
15 0 1 0
$EndNodes
$Elements
2
61 1 5 7 1 2 10 -20 42 12
72 2 2 7 2 42 12 15
$EndElements
"#;
    let doc = MshDocument::read(s.as_bytes(), 2).unwrap();
    let mut bytes = vec![];
    doc.write(&mut bytes).unwrap();
    assert_eq!(doc.tags(), MshDocument::read(&bytes, 2).unwrap().tags());
    assert_eq!(doc.tags().names[&(1, 7)], "left wall");
    let field = MshDocument::read(format!("{s}$NodeData\n").as_bytes(), 2).unwrap();
    assert!(field.write(Vec::new()).is_err());
}
