use rmesh_cdt::volume::Surface;
use rmesh_geometry::distance2;
use rmesh_io::{model::Model, ply, read_surface, stl};
use rmesh_quality::{angle_range, inspect};
use std::collections::BTreeSet;
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-9, "{x} != {y}")
}
fn cube() -> Surface {
    read_surface(include_str!("../examples/box.obj")).unwrap()
}
fn hollow() -> Surface {
    read_surface(include_str!("../examples/cavity.obj")).unwrap()
}
fn validate_frozen(s: &Surface, b: usize, total: f64) {
    let v = s.preserve_facets(b).unwrap();
    assert_eq!(&v.markers, s.markers());
    let m = &v.mesh;
    near(inspect(m).unwrap().total_measure, total);
    for f in rmesh_topology::facets(m).unwrap() {
        if let Some(i) = f.neighbour {
            let [a, b, c, d] = m.vertices(&m.cells()[f.owner]);
            for &j in &m.cells()[i] {
                assert!(rmesh_predicates::insphere(a, b, c, d, m.points()[j]) <= 0.)
            }
        }
    }
}
#[test]
fn locked_cube() {
    validate_frozen(&cube(), 1, 1.)
}
#[test]
fn locked_cavity_and_disconnected_shells() {
    validate_frozen(&hollow(), 0, 0.875);
    validate_frozen(
        &read_surface(include_str!("../examples/facing.obj")).unwrap(),
        0,
        0.625,
    )
}
#[test]
fn nested_rings() {
    let ring = |a: f64, b: f64| vec![[a, a, 0.], [b, a, 0.], [b, b, 0.], [a, b, 0.]];
    let m = rmesh_cdt::rings(&[ring(0., 6.), ring(1., 5.), ring(2., 4.)], 100).unwrap();
    near(inspect(&m).unwrap().total_measure, 24.);
    assert!(rmesh_cdt::rings(&[ring(0., 2.), ring(1., 3.)], 20).is_err());
}
#[test]
fn allhex_cavity() {
    let source = hollow().generate(60).unwrap().mesh;
    let m = rmesh_refine::all_hex(&source).unwrap();
    assert_eq!(m.cells().len(), 4 * source.cells().len());
    assert_eq!(
        m.report().boundary_faces,
        3 * inspect(&source).unwrap().boundary_faces
    );
    assert!(m.cells().iter().all(|c| c.gmsh() == 5));
    near(m.report().total_measure, 0.875);
}
#[test]
fn inward_outward_walls_and_rejection() {
    let wall = cube();
    let n = wall.points().len();
    for h in [-0.02, 0.02] {
        let m = rmesh_boundary::normal_layers(&wall, h, 1.2, 3).unwrap();
        assert_eq!(m.cells().len(), 36);
        assert_eq!(m.report().boundary_faces, 24);
        for i in 0..n {
            near(
                distance2(m.points()[i], m.points()[i + 3 * n]).sqrt(),
                h.abs() * 3.64,
            )
        }
        assert_eq!(m.points()[n][0].signum(), -h.signum())
    }
    assert!(rmesh_boundary::normal_layers(&wall, -1., 1., 1).is_err());
}
#[test]
fn curved_wall() {
    let wall = read_surface(include_str!(
        "../integrations/solidcore/examples/cylinder.obj"
    ))
    .unwrap();
    let m = rmesh_boundary::normal_layers(&wall, 0.02, 1.1, 3).unwrap();
    assert_eq!(m.cells().len(), 1050);
    assert!(m.report().min_quality > 0.);
}
#[test]
fn stl_variants() {
    let s = cube();
    let mut ascii = String::from("solid test\n");
    let mut bytes = vec![0; 80];
    bytes[..5].copy_from_slice(b"solid");
    bytes.extend(12u32.to_le_bytes());
    for t in s.markers().keys() {
        ascii.push_str("facet normal 0 0 0\nouter loop\n");
        bytes.extend([0; 12]);
        for &i in t {
            let p = s.points()[i];
            ascii.push_str(&format!("vertex {} {} {}\n", p[0], p[1], p[2]));
            for x in p {
                bytes.extend((x as f32).to_le_bytes())
            }
        }
        bytes.extend([0; 2]);
        ascii.push_str("endloop\nendfacet\n");
    }
    ascii.push_str("endsolid test\n");
    for input in [ascii.as_bytes(), bytes.as_slice()] {
        let s = stl(input).unwrap();
        assert_eq!(s.points().len(), 8);
        near(
            inspect(&s.generate(30).unwrap().mesh)
                .unwrap()
                .total_measure,
            1.,
        );
    }
    bytes.pop();
    assert!(stl(&bytes).is_err());
    assert!(stl(b"solid t\nfacet normal 0 0 0").is_err())
}
#[test]
fn ply_variants() {
    for f in ["ascii", "binary_little_endian", "binary_big_endian"] {
        let s = cube();
        let mut buf=format!("ply\nformat {f} 1.0\nelement vertex 8\nproperty double y\nproperty double x\nproperty double z\nelement face 12\nproperty list uchar int vertex_indices\nproperty uchar patch\nend_header\n").into_bytes();
        for &[x, y, z] in s.points() {
            for v in [y, x, z] {
                if f == "ascii" {
                    buf.extend(format!("{v} ").as_bytes())
                } else {
                    buf.extend(if f.ends_with("little_endian") {
                        v.to_le_bytes()
                    } else {
                        v.to_be_bytes()
                    })
                }
            }
        }
        for (t, &tag) in s.markers() {
            if f == "ascii" {
                buf.extend(format!("3 {} {} {} {tag}\n", t[0], t[1], t[2]).as_bytes())
            } else {
                buf.push(3);
                for &i in t {
                    buf.extend(if f.ends_with("little_endian") {
                        (i as i32).to_le_bytes()
                    } else {
                        (i as i32).to_be_bytes()
                    })
                }
                buf.push(tag as u8)
            }
        }
        let got = ply(&buf).unwrap();
        assert_eq!(got.points(), s.points());
        assert_eq!(got.markers(), s.markers());
    }
}
fn model() -> Model {
    Model::from_22(include_bytes!("../examples/generated/cavity.msh"), 3).unwrap()
}
fn round(m: &Model) {
    let mut b = vec![];
    m.write41(&mut b).unwrap();
    let s = std::str::from_utf8(&b).unwrap();
    assert_eq!(&Model::read41(s).unwrap(), m);
    assert!(Model::read41(&s.replace("$EndNodes", "")).is_err());
}
#[test]
fn groups_and_parametric_blocks() {
    let mut m = model();
    m.entities.get_mut(&(2, 40)).unwrap().groups.push(11);
    m.names.insert((2, 11), "inner heat flux".to_string());
    let n = m.nodes.get_mut(&1).unwrap();
    n.param = vec![0.; n.entity.0];
    round(&m);
    assert!(Model::read41("$MeshFormat\n4.1 1 8\n$EndMeshFormat").is_err());
}
#[test]
fn quadratic_edges_and_jacobians() {
    let m = model();
    let (q, edges) = m.quadratic().unwrap();
    round(&q);
    assert_eq!(q.nodes.len(), m.nodes.len() + edges.len());
    let mut sum = 0.;
    for e in q.elements.values() {
        if e.kind == 11 {
            let x = std::array::from_fn(|i| q.nodes[&e.nodes[i]].xyz);
            let (vol, lower) = rmesh_quality::tet10_measure(x).unwrap();
            near(lower, 6. * vol);
            sum += vol;
            for (k, (a, b)) in [(0, 1), (1, 2), (2, 0), (0, 3), (2, 3), (1, 3)]
                .into_iter()
                .enumerate()
            {
                let mut key = [e.nodes[a], e.nodes[b]];
                key.sort_unstable();
                assert_eq!(edges[&key], e.nodes[4 + k])
            }
            let mut bad = x;
            bad[4] = x[0];
            assert!(rmesh_quality::tet10_measure(bad).is_err())
        } else {
            assert_eq!(e.kind, 9)
        }
    }
    near(sum, 0.875);
}
#[test]
fn local_inverse() {
    for (m, c, r) in [
        (model(), [0.; 3], 0.6),
        (
            Model::from_22(include_bytes!("../examples/generated/tri.msh"), 2).unwrap(),
            [0.; 3],
            1.1,
        ),
    ] {
        let (fine, n) = m.local_split(c, r).unwrap();
        assert!(n > 0);
        round(&fine);
        let (back, count) = fine.local_coarsen(c, r).unwrap();
        assert_eq!(n, count);
        round(&back);
        assert_eq!(back.nodes, m.nodes);
        assert_eq!(back.names, m.names);
        for (id, e) in &m.elements {
            let copy = &back.elements[id];
            assert_eq!(e.entity, copy.entity);
            let set = |v: &[usize]| v.iter().copied().collect::<BTreeSet<_>>();
            assert_eq!(set(&copy.nodes), set(&e.nodes))
        }
    }
}
#[test]
fn region_graph_rejects_overlap() {
    let s = cube();
    let shell: Vec<_> = s.markers().iter().map(|(&k, &v)| (k, v)).collect();
    assert!(rmesh_cdt::volume::partition(s.points().to_vec(), &[shell.clone(), shell], 10).is_err())
}
#[test]
fn dihedral_improvement() {
    let s = hollow().generate(60).unwrap().mesh;
    let (optimized, _) = rmesh_optimize::improve_dihedrals(&s, 35., 12, |_, _| true).unwrap();
    let quality = |m| {
        let [lo, hi] = angle_range(m).unwrap();
        lo.min(180. - hi)
    };
    assert!(quality(&optimized) >= quality(&s));
    near(inspect(&optimized).unwrap().total_measure, 0.875);
    let a = 2f64.sqrt() / 2.;
    let [lo, hi] =
        rmesh_quality::dihedrals([[0., 0., 0.], [1., 0., 0.], [0.5, 0.5, a], [0.5, -0.5, a]])
            .unwrap();
    near(lo, hi);
    near(lo, (1f64 / 3.).acos().to_degrees())
}

#[test]
fn quadratic_interpolation() {
    let tri = [
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [0.5, 0., 0.],
        [0.5, 0.5, 0.],
        [0., 0.5, 0.],
    ];
    let basis = rmesh_geometry::tri6([1. / 3., 1. / 3.]);
    near(basis.values.iter().sum(), 1.);
    near(
        basis
            .values
            .iter()
            .zip(tri)
            .map(|(w, [x, y, _])| w * (x * x + x * y))
            .sum(),
        2. / 9.,
    );
    let nodes = [
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [0.5, 0., 0.],
        [0.5, 0.5, 0.],
        [0., 0.5, 0.],
        [0., 0., 0.5],
        [0., 0.5, 0.5],
        [0.5, 0., 0.5],
    ];
    for (i, p) in nodes.iter().enumerate() {
        let b = rmesh_geometry::tet10(*p);
        for (j, &v) in b.values.iter().enumerate() {
            near(v, if i == j { 1. } else { 0. })
        }
    }
    let q = [0.1, 0.2, 0.3];
    let b = rmesh_geometry::tet10(q);
    near(distance2(b.map(&nodes), q), 0.);
    for (j, col) in b.jacobian_columns(&nodes).iter().enumerate() {
        near(distance2(*col, nodes[j + 1]), 0.)
    }
}
#[test]
fn size_field_budget() {
    let m = model();
    assert!(m.refine_to([0.; 3], 0.8, 0.001, 1).is_err());
    let (f, n) = m.refine_to([0.; 3], 0.8, 0.006, 500).unwrap();
    assert!(n > 0);
    for e in f.elements.values().filter(|e| e.kind == 4) {
        let p: Vec<_> = e.nodes.iter().map(|i| f.nodes[i].xyz).collect();
        if distance2(rmesh_geometry::centroid(&p).unwrap(), [0.; 3]) <= 0.64 {
            assert!(rmesh_geometry::signed_measure(&p).unwrap() <= 0.00600000001)
        }
    }
    assert_eq!(m.names, f.names);
    round(&f)
}
#[test]
fn open_wall_and_flipped_winding() {
    let p = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    for h in [-0.1, 0.1] {
        let m = rmesh_boundary::normal_patch(&p, vec![[0, 1, 2], [0, 3, 2]], h, 1., 2).unwrap();
        near(m.report().total_measure, 0.2);
        near(m.points()[8][2], 2. * h);
    }
}
#[test]
fn hexify_keeps_patch_area() {
    let src = model();
    let m = src.hexify().unwrap();
    round(&m);
    assert_eq!(m.names, src.names);
    near(m.linear(3).unwrap().report().total_measure, 0.875);
    let mut area = 0.;
    for e in m.elements.values().filter(|e| e.entity == (2, 40)) {
        let p: Vec<_> = e.nodes.iter().map(|i| m.nodes[i].xyz).collect();
        area += distance2(rmesh_hybrid::vector(&p).unwrap(), [0.; 3]).sqrt();
    }
    near(area, 1.5)
}

#[test]
fn sheet_tags_and_parser_errors() {
    let wall = rmesh_io::load_sheet(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../integrations/solidcore/examples/cylinder.obj"
    ))
    .unwrap();
    let (p, t) = wall.selected(Some(74)).unwrap();
    let ids = vec![74; t.len()];
    let m = rmesh_boundary::normal_patch(&p, t, 0.05, 1.2, 3).unwrap();
    let tagged = Model::wall(&m, &ids, p.len()).unwrap();
    assert_eq!(tagged.names[&(2, 74)], "wall_74");
    assert_eq!(tagged.names.len(), 4);
    round(&tagged);
    assert!(wall.selected(Some(10000)).is_err());
}
#[test]
fn malformed_and_extra_sections_fail() {
    let mut bytes = Vec::new();
    model().write41(&mut bytes).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    for bad in [
        text.replace("$EndNodes", ""),
        text.replace("$Nodes", "$Unknown"),
        text.replace("4.1 0 8", "4.1 1 8"),
        format!("{text}$NodeData\n1\n$EndNodeData"),
    ] {
        assert!(Model::read41(&bad).is_err());
    }
}
