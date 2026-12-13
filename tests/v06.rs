use rmesh_io::{model::Model, read_surface};
use rmesh_quality::{angle_violations, inspect};
fn legal(m: &rmesh_core::TetMesh) {
    for f in rmesh_topology::facets(m).unwrap() {
        if let Some(j) = f.neighbour {
            let [a, b, c, d] = m.vertices(&m.cells()[f.owner]);
            for x in m.vertices(&m.cells()[j]) {
                assert!(!rmesh_predicates::in_open_sphere(a, b, c, d, x));
            }
        }
    }
}
#[test]
fn large_constrained_cone() {
    let s = read_surface(include_str!("../examples/cone.obj")).unwrap();
    assert!(s.generate(0).is_err());
    let v = s.preserve_facets(0).unwrap();
    assert_eq!(v.mesh.points().len(), 257);
    assert_eq!(v.mesh.cells().len(), 254);
    assert_eq!(&v.markers, s.markers());
    assert!((inspect(&v.mesh).unwrap().total_measure - 305363052000.).abs() < 0.001);
    legal(&v.mesh);
}
#[test]
fn constrained_relaxation() {
    let s = read_surface(include_str!("../examples/concave.obj")).unwrap();
    let m = s.preserve_facets(1).unwrap().mesh;
    assert_eq!(angle_violations(&m, 22.).unwrap(), 2);
    let (n, k) = rmesh_optimize::relax_delaunay(&m, 22., 12).unwrap();
    assert!(k > 0);
    assert_eq!(n.cells(), m.cells());
    assert_eq!(&n.points()[..s.points().len()], s.points());
    assert_eq!(angle_violations(&n, 22.).unwrap(), 0);
    assert!(inspect(&n).unwrap().min_quality >= inspect(&m).unwrap().min_quality);
    legal(&n);
}
#[test]
fn separate_obstacle() {
    let obstacle = read_surface(include_str!("../examples/obstacle.obj")).unwrap();
    let p = [[0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
    let fit =
        |f| rmesh_boundary::fit_against(&p, vec![[0, 1, 2], [0, 2, 3]], 0.1, 1., 4, f, &obstacle);
    assert!(fit(1.).is_err());
    let m = fit(0.1).unwrap().mesh;
    assert!(m.points().iter().all(|p| p[2] < 1.2));
    assert!((m.report().total_measure - 0.09).abs() < 1e-9);
}
#[test]
fn core_seam() {
    let s = read_surface(include_str!("../examples/box.obj")).unwrap();
    let wall = rmesh_boundary::normal_layers(&s, -0.05, 1., 2).unwrap();
    let m = rmesh_boundary::fill_core(&wall, 8, 1).unwrap();
    assert_eq!(
        m.faces()
            .iter()
            .filter(|f| f
                .neighbour
                .is_some_and(|j| m.cells()[j].gmsh() != m.cells()[f.owner].gmsh()))
            .count(),
        12
    );
    assert_eq!(m.report().boundary_faces, 12);
    assert!((m.report().total_measure - 1.).abs() < 1e-12);
    let out = rmesh_io::model::Model::wall(&m, &[3; 12], 8).unwrap();
    assert_eq!(out.names[&(3, 2)], "core");
    let outside = rmesh_boundary::normal_layers(&s, 0.05, 1., 2).unwrap();
    assert!(rmesh_boundary::fill_core(&outside, 8, 1).is_err());
}
#[test]
fn volumetric_axis_field() {
    let src = Model::from_22(include_bytes!("../examples/generated/cavity.msh"), 3).unwrap();
    let regular = src.hexify().unwrap();
    let m = src
        .hexify_field(&[([0.; 3], [1., 0., 0.]), ([1.; 3], [0., 1., 1.])])
        .unwrap();
    assert_eq!(m.elements, regular.elements);
    assert_ne!(m.nodes, regular.nodes);
    assert_eq!(m.names, src.names);
    let geom = m.linear(3).unwrap();
    assert!(geom.cells().iter().all(|c| c.gmsh() == 5));
    assert!((geom.report().total_measure - 0.875).abs() < 1e-10);
    assert!(geom.report().min_quality >= regular.linear(3).unwrap().report().min_quality * 0.95);
    assert!(src.hexify_field(&[([0.; 3], [0.; 3])]).is_err());
}
#[test]
fn cross_sweep() {
    let tri = rmesh_cdt::polygon(
        rmesh_io::read_points(include_str!("../examples/footprint.txt"), 2).unwrap(),
    )
    .unwrap();
    let q =
        rmesh_recombine::cross_quads(&tri, 0.35, &[[0., 0., 0.], [2., 0., 25.], [0., 2., -20.]])
            .unwrap();
    let m = rmesh_extrude::layers(&q, &[0., 0.2, 0.6, 1.]).unwrap();
    assert_eq!(m.cells().len(), 33);
    assert!(m.cells().iter().all(|c| c.gmsh() == 5));
    assert!((m.report().total_measure - 3.3).abs() < 1e-10);
}

#[test]
fn morton_preserves_ids() {
    let p = vec![[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0.1; 3], [0.; 3]];
    let t = rmesh_delaunay::tetrahedralize_morton(p.clone()).unwrap();
    assert_eq!(t.points(), p);
    assert_eq!(t.cells().len(), 4);
    legal(&t);
}
#[test]
fn curved_transition() {
    let s = read_surface(include_str!(
        "../integrations/solidcore/examples/cylinder.obj"
    ))
    .unwrap();
    let wall = rmesh_boundary::normal_layers(&s, -0.04, 1.2, 3).unwrap();
    let v = rmesh_boundary::fill_core(&wall, s.points().len(), 1).unwrap();
    assert_eq!(v.report().boundary_faces, 350);
    assert_eq!(v.cells().len(), 1400);
    assert!((v.report().total_measure - 1526.1126001179562).abs() < 1e-7);
}

#[test]
fn thin_interior_star() {
    let p = vec![
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [0.3, 0.3, 0.00001],
    ];
    let m = rmesh_delaunay::tetrahedralize(p).unwrap();
    let (n, _) = rmesh_optimize::relax_delaunay(&m, 10., 12).unwrap();
    let angle = rmesh_quality::angle_range;
    println!("thin star {:?} -> {:?}", angle(&m), angle(&n));
    assert!(angle(&m).unwrap()[0] < 0.01);
    assert_eq!(angle_violations(&n, 10.).unwrap(), 0);
    assert_eq!(n.cells(), m.cells());
    assert_eq!(&n.points()[..4], &m.points()[..4]);
    legal(&n);
}
