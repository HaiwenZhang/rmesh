//! Indexed simplices. Triangles use the XY plane, tetrahedra use XYZ.
use std::collections::BTreeSet;
pub type Point = [f64; 3];
pub type Result<T> = std::result::Result<T, &'static str>;
pub type TriMesh = Mesh<3>;
pub type TetMesh = Mesh<4>;

#[derive(Clone, Debug, PartialEq)]
pub struct Mesh<const N: usize> {
    points: Vec<Point>,
    cells: Vec<[usize; N]>,
}

/// Keep determinant products away from underflow and overflow.
pub fn check_points(points: &[Point], planar: bool) -> Result<()> {
    let mut seen = BTreeSet::new();
    for &p in points {
        if planar && p[2] != 0. {
            return Err("2D points must have z=0");
        }
        if p.iter()
            .any(|&x| x != 0. && !(1e-30..=1e30).contains(&x.abs()))
        {
            return Err("invalid coordinate: expected zero or magnitude 1e-30..1e30");
        }
        if !seen.insert(p.map(|x| if x == 0. { 0 } else { x.to_bits() })) {
            return Err("duplicate point");
        }
    }
    Ok(())
}
impl<const N: usize> Mesh<N> {
    /// Checks connectivity and coordinates. Use rmesh-quality for geometric validation.
    pub fn new(points: Vec<Point>, cells: Vec<[usize; N]>) -> Result<Self> {
        if !matches!(N, 3 | 4) || cells.is_empty() {
            return Err("expected nonempty triangles or tetrahedra");
        }
        check_points(&points, N == 3)?;
        let mut seen = BTreeSet::new();
        for mut c in cells.iter().copied() {
            c.sort_unstable();
            if c[N - 1] >= points.len() || c.windows(2).any(|v| v[0] == v[1]) || !seen.insert(c) {
                return Err("invalid or duplicate cell");
            }
        }
        Ok(Self { points, cells })
    }
    pub fn points(&self) -> &[Point] {
        &self.points
    }
    pub fn cells(&self) -> &[[usize; N]] {
        &self.cells
    }
    pub fn vertices(&self, c: &[usize; N]) -> [Point; N] {
        c.map(|i| self.points[i])
    }
}

/// Linear elements in Gmsh node order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cell {
    Triangle([usize; 3]),
    Quadrangle([usize; 4]),
    Tetrahedron([usize; 4]),
    Hexahedron([usize; 8]),
    Prism([usize; 6]),
    Pyramid([usize; 5]),
}
impl Cell {
    pub fn nodes(&self) -> &[usize] {
        match self {
            Self::Triangle(a) => a,
            Self::Quadrangle(a) | Self::Tetrahedron(a) => a,
            Self::Hexahedron(a) => a,
            Self::Prism(a) => a,
            Self::Pyramid(a) => a,
        }
    }
    pub fn dim(&self) -> usize {
        if matches!(self, Self::Triangle(_) | Self::Quadrangle(_)) {
            2
        } else {
            3
        }
    }
    pub fn gmsh(&self) -> usize {
        match self {
            Self::Triangle(_) => 2,
            Self::Quadrangle(_) => 3,
            Self::Tetrahedron(_) => 4,
            Self::Hexahedron(_) => 5,
            Self::Prism(_) => 6,
            Self::Pyramid(_) => 7,
        }
    }
    pub fn vtk(&self) -> usize {
        [0, 0, 5, 9, 10, 12, 13, 14][self.gmsh()]
    }
    pub fn faces(&self) -> Vec<Vec<usize>> {
        use Cell::*;
        match *self {
            Triangle([a, b, c]) => vec![vec![a, b], vec![b, c], vec![c, a]],
            Quadrangle([a, b, c, d]) => vec![vec![a, b], vec![b, c], vec![c, d], vec![d, a]],
            Tetrahedron([a, b, c, d]) => {
                vec![vec![a, c, b], vec![a, b, d], vec![b, c, d], vec![c, a, d]]
            }
            Pyramid([a, b, c, d, e]) => vec![
                vec![a, d, c, b],
                vec![a, b, e],
                vec![b, c, e],
                vec![c, d, e],
                vec![d, a, e],
            ],
            Prism([a, b, c, d, e, f]) => vec![
                vec![a, c, b],
                vec![d, e, f],
                vec![a, b, e, d],
                vec![b, c, f, e],
                vec![c, a, d, f],
            ],
            Hexahedron([a, b, c, d, e, f, g, h]) => vec![
                vec![a, d, c, b],
                vec![e, f, g, h],
                vec![a, b, f, e],
                vec![b, c, g, f],
                vec![c, d, h, g],
                vec![d, a, e, h],
            ],
        }
    }
}
