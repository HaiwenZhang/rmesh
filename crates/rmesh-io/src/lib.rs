//! Whitespace point lists, Gmsh 2.2 ASCII, legacy VTK and face tables.
use rmesh_core::{Mesh, Point};
use rmesh_geometry::area_vector;
use rmesh_topology::facets;
use std::io::{self, Error, ErrorKind, Write};
fn invalid(msg: &str) -> Error {
    Error::new(ErrorKind::InvalidData, msg.to_string())
}
pub fn read_points(text: &str, dim: usize) -> io::Result<Vec<Point>> {
    if !matches!(dim, 2 | 3) {
        return Err(invalid("expected dimension 2 or 3"));
    }
    let mut points = Vec::new();
    for (row, line) in text.lines().enumerate() {
        let fields: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        if fields.is_empty() {
            continue;
        }
        let err = || {
            invalid(&format!(
                "line {}: expected {dim} finite coordinates",
                row + 1
            ))
        };
        if fields.len() != dim {
            return Err(err());
        }
        let mut p = [0f64; 3];
        for (x, s) in p.iter_mut().zip(fields) {
            *x = s.parse().map_err(|_| err())?;
            if !x.is_finite() {
                return Err(err());
            }
        }
        points.push(p)
    }
    Ok(points)
}
pub fn msh<const N: usize>(m: &Mesh<N>, mut w: impl Write) -> io::Result<()> {
    let (dim, edge, kind) = if N == 3 { (2, 1, 2) } else { (3, 2, 4) };
    let boundary: Vec<_> = facets(m)
        .map_err(invalid)?
        .into_iter()
        .filter(|f| f.neighbour.is_none())
        .collect();
    writeln!(
        w,
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n{} 1 \"boundary\"\n{dim} 2 \"domain\"\n$EndPhysicalNames\n$Nodes\n{}",
        dim - 1,
        m.points().len()
    )?;
    for (i, [x, y, z]) in m.points().iter().enumerate() {
        writeln!(w, "{} {x} {y} {z}", i + 1)?
    }
    writeln!(
        w,
        "$EndNodes\n$Elements\n{}",
        boundary.len() + m.cells().len()
    )?;
    for (i, c) in boundary
        .iter()
        .map(|f| (edge, 1, f.nodes.as_slice()))
        .chain(m.cells().iter().map(|c| (kind, 2, c.as_slice())))
        .enumerate()
    {
        write!(w, "{} {} 2 {} {}", i + 1, c.0, c.1, c.1)?;
        for j in c.2 {
            write!(w, " {}", j + 1)?
        }
        writeln!(w)?;
    }
    writeln!(w, "$EndElements")
}
pub fn vtk<const N: usize>(m: &Mesh<N>, mut w: impl Write) -> io::Result<()> {
    writeln!(
        w,
        "# vtk DataFile Version 3.0\nrmesh\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS {} double",
        m.points().len()
    )?;
    for [x, y, z] in m.points() {
        writeln!(w, "{x} {y} {z}")?
    }
    let n = m.cells().len();
    writeln!(w, "CELLS {n} {}", n * (N + 1))?;
    for c in m.cells() {
        write!(w, "{N}")?;
        for j in c {
            write!(w, " {j}")?
        }
        writeln!(w)?;
    }
    writeln!(w, "CELL_TYPES {n}")?;
    for _ in m.cells() {
        writeln!(w, "{}", if N == 3 { 5 } else { 10 })?
    }
    Ok(())
}
pub fn face_csv<const N: usize>(m: &Mesh<N>, w: impl Write) -> io::Result<()> {
    faces_with_markers(m, w, None)
}
pub fn volume_csv(v: &rmesh_cdt::volume::Volume, w: impl Write) -> io::Result<()> {
    faces_with_markers(&v.mesh, w, Some(&v.markers))
}
fn faces_with_markers<const N: usize>(
    m: &Mesh<N>,
    mut w: impl Write,
    markers: Option<&rmesh_cdt::volume::Markers>,
) -> io::Result<()> {
    let header = if markers.is_some() { ",patch" } else { "" };
    writeln!(w, "owner,neighbour,nodes,sx,sy,sz{header}")?;
    for f in facets(m).map_err(invalid)? {
        let pts: Vec<_> = f.nodes.iter().map(|&i| m.points()[i]).collect();
        let [x, y, z] = area_vector(&pts).ok_or_else(|| invalid("unsupported face"))?;
        let nodes = f
            .nodes
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        let patch = if let Some(map) = markers {
            if f.neighbour.is_some() {
                ",0".to_owned()
            } else {
                let mut key = f.nodes.clone();
                key.sort_unstable();
                format!(
                    ",{}",
                    map.get(key.as_slice())
                        .ok_or_else(|| invalid("missing patch"))?
                )
            }
        } else {
            String::new()
        };
        writeln!(
            w,
            "{},{},{nodes},{x},{y},{z}{patch}",
            f.owner,
            f.neighbour.map(|i| i.to_string()).unwrap_or_default()
        )?;
    }
    Ok(())
}
mod reader;
pub use reader::read_msh;
mod mixed;
pub use mixed::{hybrid_csv, hybrid_msh, hybrid_vtk, read_hybrid_vtk};
pub use reader::read_hybrid_msh;
mod plc;
pub use plc::{read_surface, volume_msh};

pub use reader::{MshDocument, MshElement, MshTags};
mod soup;
pub use soup::{Sheet, load_sheet, load_surface, ply, stl};
pub mod model;
mod model_ops;
pub mod wire;
pub use model_ops::Midpoints;
