use super::invalid;
use rmesh_cdt::volume::{Surface, Volume};
use rmesh_topology::facets;
use std::{
    collections::BTreeSet,
    io::{Result, Write},
};
/// OBJ triangle subset: positive, one-based vertex indices and optional numeric groups.
pub fn read_surface(text: &str) -> Result<Surface> {
    obj(text)?.closed()
}
pub(super) fn obj(text: &str) -> Result<super::soup::Sheet> {
    let mut p = Vec::new();
    let mut faces = Vec::new();
    let mut tag = 1;
    for (i, line) in text.lines().enumerate() {
        let err = || {
            invalid(&format!(
                "line {}: expected v x y z, g number or f i j k",
                i + 1
            ))
        };
        let fields: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        match fields.as_slice() {
            [] | ["o" | "s" | "vn" | "vt" | "mtllib" | "usemtl", ..] => {}
            ["v", x, y, z] => p.push([
                x.parse().map_err(|_| err())?,
                y.parse().map_err(|_| err())?,
                z.parse().map_err(|_| err())?,
            ]),
            ["g", n] => tag = n.parse().map_err(|_| err())?,
            ["f", a, b, c] => {
                let id = |v: &str| {
                    v.split('/')
                        .next()
                        .and_then(|s| s.parse::<usize>().ok())
                        .and_then(|j| j.checked_sub(1))
                        .ok_or_else(err)
                };
                faces.push(([id(a)?, id(b)?, id(c)?], tag));
            }
            _ => return Err(err()),
        }
    }
    Ok(super::soup::Sheet { points: p, faces })
}
/// Write surface patches as dimension-2 physical groups; the volume has tag 1.
pub fn volume_msh(v: &Volume, mut w: impl Write) -> Result<()> {
    let m = &v.mesh;
    let groups: BTreeSet<_> = v.markers.values().collect();
    writeln!(
        w,
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n{}",
        groups.len() + 1
    )?;
    for id in groups {
        writeln!(w, "2 {id} \"patch_{id}\"")?
    }
    writeln!(
        w,
        "3 1 \"domain\"\n$EndPhysicalNames\n$Nodes\n{}",
        m.points().len()
    )?;
    for (i, [x, y, z]) in m.points().iter().enumerate() {
        writeln!(w, "{} {x} {y} {z}", i + 1)?
    }
    writeln!(
        w,
        "$EndNodes\n$Elements\n{}",
        m.cells().len() + v.markers.len()
    )?;
    let mut id = 0;
    for f in facets(m)
        .map_err(invalid)?
        .into_iter()
        .filter(|f| f.neighbour.is_none())
    {
        let mut key = f.nodes.clone();
        key.sort_unstable();
        let tag = v
            .markers
            .get(key.as_slice())
            .ok_or_else(|| invalid("untagged boundary"))?;
        id += 1;
        write!(w, "{id} 2 2 {tag} {tag}")?;
        for j in f.nodes {
            write!(w, " {}", j + 1)?
        }
        writeln!(w)?;
    }
    if id != v.markers.len() {
        return Err(invalid("extra boundary marker"));
    }
    for t in m.cells() {
        id += 1;
        write!(w, "{id} 4 2 1 1")?;
        for j in t {
            write!(w, " {}", j + 1)?
        }
        writeln!(w)?;
    }
    writeln!(w, "$EndElements")
}
