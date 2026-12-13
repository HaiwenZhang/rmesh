use rmesh_core::{Point, TriMesh};
use rmesh_delaunay::{tetrahedralize, triangulate};
use rmesh_geometry::*;
use rmesh_io::read_points;
use rmesh_predicates::*;
use rmesh_quality::inspect;
use rmesh_topology::facets;
fn xy(x: f64, y: f64) -> Point {
    [x, y, 0.]
}
fn cube() -> Vec<Point> {
    read_points(include_str!("../examples/cube.txt"), 3).unwrap()
}
fn square() -> Vec<Point> {
    cube()[..4].to_vec()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-11, "{a} != {b}")
}
#[test]
fn cancellation_preserves_orientation() {
    let n = 134217728.;
    // The two rounded products are equal although the exact determinant is one.
    assert_eq!(orient2d(xy(n, n - 1.), xy(n + 1., n), xy(0., 0.)), 1.);
    assert_eq!(
        orient3d(xy(0., 0.), xy(n, n - 1.), xy(n + 1., n), [0., 0., 1.]),
        1.
    );
}
#[test]
fn ties_and_one_ulp() {
    let p = cube();
    assert_eq!(incircle(p[0], p[1], p[2], p[3]), 0.);
    assert_eq!(insphere(p[0], p[1], p[2], p[4], p[6]), 0.);
    assert!(insphere(p[0], p[1], p[2], p[4], [1., 1., 1f64.next_up()]) < 0.);
    assert!(insphere(p[0], p[1], p[2], p[4], [1., 1., 1f64.next_down()]) > 0.);
}
#[test]
fn invalid_input_is_rejected() {
    assert!(tetrahedralize(square()).is_err());
    assert!(triangulate(vec![xy(1., 1.); 3]).is_err());
    assert!(triangulate(vec![xy(0., 0.), xy(1., 1.), xy(2., 2.)]).is_err());
    assert!(read_points("1 nan", 2).is_err());
    assert!(read_points("1 2 3", 2).is_err());
    assert!(TriMesh::new(square(), vec![[0, 1, 4]]).is_err());
    assert!(TriMesh::new(square(), vec![[0, 1, 2], [1, 0, 2]]).is_err());
}
#[test]
fn concave_ring_both_windings() {
    let mut p = read_points(include_str!("../examples/l-shape.txt"), 2).unwrap();
    for _ in 0..2 {
        let m = rmesh_cdt::polygon(p.clone()).unwrap();
        close(inspect(&m).unwrap().total_measure, 3.);
        let faces = facets(&m).unwrap();
        for i in 0..p.len() {
            assert!(faces.iter().any(|f| f.neighbour.is_none()
                && f.nodes.contains(&i)
                && f.nodes.contains(&((i + 1) % p.len()))))
        }
        for f in faces {
            if let Some(j) = f.neighbour {
                let [a, b, c] = m.vertices(&m.cells()[f.owner]);
                for &k in &m.cells()[j] {
                    assert!(incircle(a, b, c, p[k]) <= 0.)
                }
            }
        }
        p.reverse()
    }
}
#[test]
fn crossed_ring_rejected() {
    let mut p = square();
    p.swap(1, 2);
    assert!(rmesh_cdt::polygon(p).is_err())
}
#[test]
fn shared_edge_split_once() {
    let m = rmesh_refine::uniform(&triangulate(square()).unwrap()).unwrap();
    assert_eq!((m.points().len(), m.cells().len()), (9, 8));
    close(inspect(&m).unwrap().total_measure, 1.);
}
#[test]
fn refined_cube_is_conforming_and_conservative() {
    let m = rmesh_refine::uniform(&tetrahedralize(cube()).unwrap()).unwrap();
    let r = inspect(&m).unwrap();
    close(r.total_measure, 1.);
    assert_eq!((r.boundary_faces, r.interior_faces), (48, 72));
    let mut balance = vec![[0.; 3]; m.cells().len()];
    for f in facets(&m).unwrap() {
        let p: Vec<_> = f.nodes.iter().map(|&j| m.points()[j]).collect();
        let s = area_vector(&p).unwrap();
        let v = sub(
            centroid(&p).unwrap(),
            centroid(&m.vertices(&m.cells()[f.owner])).unwrap(),
        );
        assert!((0..3).map(|j| s[j] * v[j]).sum::<f64>() > 0.);
        for (i, x) in s.into_iter().enumerate() {
            balance[f.owner][i] += x;
            if let Some(n) = f.neighbour {
                balance[n][i] -= x
            }
        }
    }
    for b in balance {
        close(distance2(b, [0.; 3]), 0.)
    }
}
#[test]
fn cube_permutations_and_extra_sites() {
    let mut p = cube();
    p.extend([[0.5; 3], [0., 0.5, 0.], [0.5, 0.5, 1.], [0.2, 0.3, 0.4]]);
    for _ in 0..p.len() {
        p.rotate_left(1);
        let m = tetrahedralize(p.clone()).unwrap();
        close(inspect(&m).unwrap().total_measure, 1.);
        for i in 0..p.len() {
            assert!(m.cells().iter().any(|t| t.contains(&i)))
        }
        for t in m.cells() {
            let [a, b, c, d] = m.vertices(t);
            for &q in &p {
                assert!(insphere(a, b, c, d, q) <= 0.)
            }
        }
    }
}
#[test]
fn planar_grid_empty_circles() {
    let p: Vec<_> = (0..25)
        .map(|i| xy((i % 5) as f64, (i / 5) as f64))
        .collect();
    let m = triangulate(p.clone()).unwrap();
    close(inspect(&m).unwrap().total_measure, 16.);
    assert_eq!(m.cells().len(), 32);
    for t in m.cells() {
        let [a, b, c] = m.vertices(t);
        for &q in &p {
            assert!(incircle(a, b, c, q) <= 0.)
        }
    }
}
#[test]
fn smoothing_freezes_boundary() {
    let mut p = square();
    p.push(xy(0.1, 0.3));
    let m = triangulate(p).unwrap();
    let s = rmesh_optimize::smooth(&m).unwrap();
    assert_eq!(&s.points()[..4], &m.points()[..4]);
    assert!(inspect(&s).unwrap().min_quality > inspect(&m).unwrap().min_quality);
}
#[test]
fn voronoi_partitions_rectangle() {
    let cells = rmesh_voronoi::clipped(&square(), xy(0., 0.), xy(1., 1.)).unwrap();
    for p in cells {
        let area: f64 = (1..p.len() - 1)
            .map(|i| orient2d(p[0], p[i], p[i + 1]) / 2.)
            .sum();
        close(area, 0.25)
    }
}
#[test]
fn kd_lookup_ties() {
    let p = cube();
    let index = rmesh_spatial::Index::new(&p).unwrap();
    assert_eq!(index.nearest([0.5; 3]), Some(0));
    assert_eq!(index.nearest([0.9; 3]), Some(6))
}
#[test]
fn malformed_topology_rejected() {
    let m = TriMesh::new(square(), vec![[0, 1, 2], [0, 1, 3]]).unwrap();
    assert!(facets(&m).is_err());
}
#[test]
fn export_counts() {
    let m = triangulate(square()).unwrap();
    let mut b = Vec::new();
    rmesh_io::msh(&m, &mut b).unwrap();
    assert!(String::from_utf8(b).unwrap().contains("$Elements\n6\n"));
    let mut b = Vec::new();
    rmesh_io::vtk(&m, &mut b).unwrap();
    assert!(String::from_utf8(b).unwrap().contains("CELLS 2 8"));
}
#[test]
fn cli_smoke() {
    let out = std::env::temp_dir().join(format!("rmesh-{}-test.msh", std::process::id()));
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_rmesh"))
        .args([
            "tet",
            concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples/cube.txt"),
        ])
        .arg(&out)
        .output()
        .unwrap();
    assert!(run.status.success());
    let data = std::fs::read_to_string(&out).unwrap();
    std::fs::remove_file(out).unwrap();
    assert!(data.contains("$Elements\n18\n"));
}
#[test]
fn msh_roundtrip_preserves_connectivity() {
    fn round<const N: usize>(m: rmesh_core::Mesh<N>) {
        let mut b = Vec::new();
        rmesh_io::msh(&m, &mut b).unwrap();
        assert_eq!(rmesh_io::read_msh::<N>(&b).unwrap(), m);
        assert!(rmesh_io::read_msh::<N>(&b[..b.len() / 2]).is_err());
    }
    round(triangulate(square()).unwrap());
    round(rmesh_refine::uniform(&tetrahedralize(cube()).unwrap()).unwrap());
}
#[test]
fn binary_msh_with_sparse_tags_and_no_separator() {
    let mut b = b"$MeshFormat\n2.2 1 8\n".to_vec();
    b.extend(1i32.to_le_bytes());
    b.extend(b"\n$EndMeshFormat\n$Nodes\n4\n");
    let ids = [10i32, 32, 9, 78];
    for (id, i) in ids.into_iter().zip([0, 1, 2, 4]) {
        b.extend(id.to_le_bytes());
        for x in cube()[i] {
            b.extend(x.to_le_bytes())
        }
    }
    b.extend(b"$EndNodes\n$Elements\n1\n");
    for v in [4i32, 1, 0, 1].into_iter().chain(ids) {
        b.extend(v.to_le_bytes())
    }
    b.extend(b"$EndElements\n");
    let m = rmesh_io::read_msh::<4>(&b).unwrap();
    close(inspect(&m).unwrap().total_measure, 1. / 6.);
}
#[test]
fn structured_grid_conserves_volume() {
    let p = (0..27)
        .map(|i| [(i % 3) as f64, ((i / 3) % 3) as f64, (i / 9) as f64])
        .collect();
    let m = tetrahedralize(p).unwrap();
    let r = inspect(&m).unwrap();
    close(r.total_measure, 8.);
    assert_eq!(r.boundary_faces, 48);
}
