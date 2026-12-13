use super::{
    invalid,
    model::{Element, Model, Node},
};
use rmesh_core::Point;
use rmesh_geometry::{centroid, distance2, signed_measure};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Result,
};
fn next(n: &mut usize) -> Result<usize> {
    *n = n.checked_add(1).ok_or_else(|| invalid("tag overflow"))?;
    Ok(*n)
}
pub type Midpoints = BTreeMap<[usize; 2], usize>;
impl Model {
    /// Straight-sided quadratic elements. Edge order follows Gmsh, including
    /// the last two Tet10 edges (2,3) and (1,3), not VTK order.
    pub fn quadratic(&self) -> Result<(Self, Midpoints)> {
        self.editable()?;
        let mut m = self.clone();
        let mut mids = Midpoints::new();
        let mut id = *m
            .nodes
            .keys()
            .next_back()
            .ok_or_else(|| invalid("no nodes"))?;
        for d in 1..=3 {
            for e in m.elements.values_mut().filter(|e| e.entity.0 == d) {
                let pairs: &[(usize, usize)] = match e.kind {
                    1 => &[(0, 1)],
                    2 => &[(0, 1), (1, 2), (2, 0)],
                    4 => &[(0, 1), (1, 2), (2, 0), (0, 3), (2, 3), (1, 3)],
                    _ => return Err(invalid("quadratic upgrade needs linear simplex elements")),
                };
                for &(i, j) in pairs {
                    let mut edge = [e.nodes[i], e.nodes[j]];
                    edge.sort_unstable();
                    let mid = if let Some(&v) = mids.get(&edge) {
                        v
                    } else {
                        let v = next(&mut id)?;
                        let [a, b] = edge.map(|i| m.nodes[&i].xyz);
                        let xyz = std::array::from_fn(|k| 0.5 * a[k] + 0.5 * b[k]);
                        if xyz == a || xyz == b {
                            return Err(invalid("collapsed midpoint"));
                        }
                        m.nodes.insert(
                            v,
                            Node {
                                xyz,
                                entity: e.entity,
                                param: vec![],
                            },
                        );
                        mids.insert(edge, v);
                        v
                    };
                    e.nodes.push(mid)
                }
                e.kind = match e.kind {
                    1 => 8,
                    2 => 9,
                    _ => 11,
                }
            }
        }
        m.validate()?;
        Ok((m, mids))
    }
    /// Mark cells by their centroid. Split into a fan around an interior
    /// vertex; the entire boundary and all existing face labels remain intact.
    pub fn local_split(&self, center: Point, radius: f64) -> Result<(Self, usize)> {
        self.split_step(center, radius, 0., usize::MAX)
    }
    pub fn refine_to(
        &self,
        center: Point,
        radius: f64,
        max_measure: f64,
        budget: usize,
    ) -> Result<(Self, usize)> {
        if max_measure <= 0. || !max_measure.is_finite() {
            return Err(invalid("invalid maximum area or volume"));
        }
        let mut count = 0;
        let mut m = self.clone();
        loop {
            let (new, n) = m.split_step(center, radius, max_measure, budget - count)?;
            if n == 0 {
                return Ok((m, count));
            }
            count += n;
            m = new;
        }
    }
    fn split_step(
        &self,
        center: Point,
        radius: f64,
        limit: f64,
        budget: usize,
    ) -> Result<(Self, usize)> {
        let dim = self.adaptable(center, radius)?;
        let mut m = self.clone();
        let mut ni = *m
            .nodes
            .keys()
            .next_back()
            .ok_or_else(|| invalid("no nodes"))?;
        let mut ei = *m
            .elements
            .keys()
            .next_back()
            .ok_or_else(|| invalid("no cells"))?;
        let mut count = 0;
        for (&id, e) in self.elements.iter().filter(|(_, e)| e.entity.0 == dim) {
            let p: Vec<_> = e.nodes.iter().map(|i| m.nodes[i].xyz).collect();
            let q = centroid(&p).ok_or_else(|| invalid("empty cell"))?;
            if distance2(q, center) > radius * radius {
                continue;
            }
            if self.positive(e)? <= limit * (1. + 1e-12) {
                continue;
            }
            if count >= budget {
                return Err(invalid("local refinement budget exhausted"));
            }
            let v = next(&mut ni)?;
            m.nodes.insert(
                v,
                Node {
                    xyz: q,
                    entity: e.entity,
                    param: vec![],
                },
            );
            for k in 0..e.nodes.len() {
                let mut child = e.clone();
                child.nodes[k] = v;
                m.positive(&child)?;
                m.elements
                    .insert(if k == 0 { id } else { next(&mut ei)? }, child);
            }
            count += 1
        }
        m.validate()?;
        Ok((m, count))
    }
    fn positive(&self, e: &Element) -> Result<f64> {
        let v: Vec<_> = e.nodes.iter().map(|i| self.nodes[i].xyz).collect();
        signed_measure(&v)
            .filter(|s| *s > 0. && s.is_finite())
            .ok_or_else(|| invalid("invalid simplex orientation"))
    }
    fn adaptable(&self, c: Point, r: f64) -> Result<usize> {
        self.editable()?;
        if !r.is_finite() || r <= 0. || c.iter().any(|x| !x.is_finite()) {
            return Err(invalid("invalid selection sphere"));
        }
        let dim = self
            .elements
            .values()
            .map(|e| e.entity.0)
            .max()
            .unwrap_or(0);
        if dim < 2
            || self
                .elements
                .values()
                .any(|e| !matches!(e.kind, 15 | 1 | 2 | 4))
            || dim == 2 && self.nodes.values().any(|n| n.xyz[2] != 0.)
        {
            return Err(invalid("expected XY Tri3 or XYZ Tet4 model"));
        }
        for e in self.elements.values().filter(|e| e.entity.0 == dim) {
            self.positive(e)?;
        }
        Ok(dim)
    }
    /// Reverse complete centroid stars only. Neither remove surface nodes nor
    /// collapse through material interfaces. One generation per call.
    pub fn local_coarsen(&self, center: Point, radius: f64) -> Result<(Self, usize)> {
        let d = self.adaptable(center, radius)?;
        let mut stars = BTreeMap::<usize, Vec<usize>>::new();
        let mut protected = BTreeSet::new();
        for (&id, e) in &self.elements {
            for &v in &e.nodes {
                if e.entity.0 == d {
                    stars.entry(v).or_default().push(id)
                } else {
                    protected.insert(v);
                }
            }
        }
        let mut m = self.clone();
        let mut count = 0;
        let mut existing: BTreeSet<Vec<_>> = self
            .elements
            .values()
            .filter(|e| e.entity.0 == d)
            .map(|e| {
                let mut v = e.nodes.clone();
                v.sort_unstable();
                v
            })
            .collect();
        for (v, ids) in stars.into_iter().rev() {
            let node = &self.nodes[&v];
            if ids.len() != d + 1
                || protected.contains(&v)
                || node.entity.0 != d
                || distance2(node.xyz, center) > radius * radius
            {
                continue;
            }
            let mut outer = BTreeSet::new();
            let mut sides = BTreeSet::new();
            let mut old = 0.;
            for &id in &ids {
                let e = &self.elements[&id];
                if e.entity != node.entity
                    || !m.elements.get(&id).is_some_and(|x| x.nodes == e.nodes)
                {
                    break;
                }
                let mut f: Vec<_> = e.nodes.iter().copied().filter(|&x| x != v).collect();
                f.sort_unstable();
                outer.extend(f.iter().copied());
                sides.insert(f);
                old += self.positive(e)?;
            }
            if sides.len() != d + 1 || outer.len() != d + 1 {
                continue;
            }
            let nodes: Vec<_> = outer.into_iter().collect();
            if existing.contains(&nodes) {
                continue;
            }
            let p: Vec<_> = nodes.iter().map(|i| self.nodes[i].xyz).collect();
            let q = centroid(&p).ok_or_else(|| invalid("no centroid"))?;
            let scale = p.iter().map(|&x| distance2(x, q)).fold(0., f64::max);
            if distance2(node.xyz, q) > scale * 1e-24 {
                continue;
            }
            let mut e = Element {
                entity: node.entity,
                kind: if d == 2 { 2 } else { 4 },
                nodes: nodes.clone(),
            };
            if self.positive(&e).is_err() {
                e.nodes.swap(0, 1)
            }
            let Ok(vol) = self.positive(&e) else { continue };
            if (old - vol).abs() > 1e-10 * vol {
                continue;
            }
            existing.insert(nodes);
            for i in &ids {
                m.elements.remove(i);
            }
            m.elements.insert(ids[0], e);
            m.nodes.remove(&v);
            count += 1;
        }
        m.validate()?;
        Ok((m, count))
    }
}

impl Model {
    pub fn load(data: &[u8], dim: usize) -> Result<Self> {
        if data.starts_with(b"$MeshFormat\n4.1") || data.starts_with(b"$MeshFormat\r\n4.1") {
            Self::decode41(data)
        } else {
            Self::from_22(data, dim)
        }
    }
    /// Geometry-only view for visualization and face diagnostics.
    pub fn linear(&self, dim: usize) -> Result<rmesh_hybrid::HybridMesh> {
        self.validate()?;
        if self.elements.values().map(|e| e.entity.0).max() != Some(dim) {
            return Err(invalid("mesh dimension mismatch"));
        }
        let ids: BTreeMap<_, _> = self
            .nodes
            .keys()
            .enumerate()
            .map(|(i, &tag)| (tag, i))
            .collect();
        let cells = self
            .elements
            .values()
            .filter(|e| e.entity.0 == dim)
            .map(|e| {
                let v: Vec<_> = e.nodes.iter().map(|k| ids[k]).collect();
                super::mixed::element(e.kind, &v)
            })
            .collect::<Result<_>>()?;
        rmesh_hybrid::HybridMesh::new(self.nodes.values().map(|n| n.xyz).collect(), cells)
            .map_err(invalid)
    }
    /// Convert a conforming tetrahedral model to hexes. Use the same subdivision
    /// for lower-dimensional elements, including internal material interfaces.
    pub fn hexify(&self) -> Result<Self> {
        self.hexify_field(&[])
    }
    /// Nearest sample gives the preferred axis. Empty input uses uniform weights.
    pub fn hexify_field(&self, samples: &[([f64; 3], [f64; 3])]) -> Result<Self> {
        if samples
            .iter()
            .any(|(p, d)| p.iter().chain(d).any(|x| !x.is_finite()) || *d == [0.; 3])
        {
            return Err(invalid("invalid direction sample"));
        }
        self.editable()?;
        if self
            .elements
            .values()
            .any(|e| !matches!(e.kind, 1 | 2 | 4 | 15))
        {
            return Err(invalid("hexify requires Tet4 and linear boundary entities"));
        }
        let mut tags: Vec<_> = self.nodes.keys().copied().collect();
        let ids: BTreeMap<_, _> = tags.iter().enumerate().map(|(i, &tag)| (tag, i)).collect();
        let cells = self
            .elements
            .values()
            .filter(|e| e.kind == 4)
            .map(|e| std::array::from_fn(|i| ids[&e.nodes[i]]))
            .collect();
        let src = rmesh_core::TetMesh::new(self.nodes.values().map(|n| n.xyz).collect(), cells)
            .map_err(invalid)?;
        let (hex, map) = if samples.is_empty() {
            rmesh_refine::hex_subdivision(&src)
        } else {
            rmesh_refine::aligned_hex(&src, |q| {
                samples
                    .iter()
                    .min_by(|a, b| {
                        rmesh_geometry::distance2(a.0, q)
                            .total_cmp(&rmesh_geometry::distance2(b.0, q))
                    })
                    .map_or([0.; 3], |s| s.1)
            })
        }
        .map_err(invalid)?;
        let mut m = self.clone();
        m.elements.clear();
        let mut node = *tags.last().ok_or_else(|| invalid("no node"))?;
        let mut eid = *self
            .elements
            .keys()
            .next_back()
            .ok_or_else(|| invalid("no element"))?;
        let start = tags.len();
        for _ in start..hex.points().len() {
            tags.push(next(&mut node)?)
        }
        let center = |a: &[usize]| -> Result<usize> {
            let mut key: Vec<_> = a.iter().map(|i| ids[i]).collect();
            key.sort_unstable();
            map.get(&key)
                .map(|&i| tags[i])
                .ok_or_else(|| invalid("boundary does not match tet mesh"))
        };
        let mut cells = hex.cells().iter();
        for (&id, e) in &self.elements {
            let mut children = Vec::new();
            let kind = match e.nodes.as_slice() {
                [a] => {
                    children.push(vec![*a]);
                    15
                }
                &[a, b] => {
                    let v = center(&[a, b])?;
                    children.extend([vec![a, v], vec![v, b]]);
                    1
                }
                &[a, b, c] => {
                    let f = center(&[a, b, c])?;
                    for [u, v, w] in [[a, b, c], [b, c, a], [c, a, b]] {
                        children.push(vec![u, center(&[u, v])?, f, center(&[u, w])?]);
                    }
                    3
                }
                [_, _, _, _] => {
                    for _ in 0..4 {
                        children.push(
                            cells
                                .next()
                                .ok_or_else(|| invalid("missing hex"))?
                                .nodes()
                                .iter()
                                .map(|&i| tags[i])
                                .collect(),
                        )
                    }
                    5
                }
                _ => return Err(invalid("bad cell")),
            };
            for (k, nodes) in children.into_iter().enumerate() {
                let tag = if k == 0 { id } else { next(&mut eid)? };
                m.elements.insert(
                    tag,
                    Element {
                        kind,
                        entity: e.entity,
                        nodes,
                    },
                );
            }
        }
        for e in m.elements.values() {
            for i in &e.nodes {
                if *i > tags[start - 1] {
                    let offset = *i - tags[start - 1] - 1;
                    let entry = m.nodes.entry(*i).or_insert_with(|| Node {
                        entity: e.entity,
                        xyz: hex.points()[start + offset],
                        param: vec![],
                    });
                    entry.entity = entry.entity.min(e.entity)
                }
            }
        }
        m.recompute_bounds()?;
        m.validate()?;
        Ok(m)
    }
}

impl Model {
    /// Tag the original wall, offset wall and side skirts separately.
    /// Each prism column inherits the source triangle's physical patch.
    pub fn wall(m: &rmesh_hybrid::HybridMesh, source: &[u32], base_nodes: usize) -> Result<Self> {
        let prisms = m.cells().iter().take_while(|c| c.gmsh() == 6).count();
        if source.is_empty()
            || prisms == 0
            || base_nodes == 0
            || !prisms.is_multiple_of(source.len())
            || m.cells()[prisms..].iter().any(|c| c.gmsh() != 4)
        {
            return Err(invalid("bad layer layout"));
        }
        let top = base_nodes
            .checked_mul(prisms / source.len())
            .ok_or_else(|| invalid("layer overflow"))?;
        if top.saturating_add(base_nodes) > m.points().len()
            || (prisms != m.cells().len()
                && m.faces()
                    .iter()
                    .any(|f| f.neighbour.is_none() && f.nodes.iter().any(|&i| i >= base_nodes)))
        {
            return Err(invalid("incomplete layer layout"));
        }
        let mut out = Self::default();
        let max = source
            .iter()
            .copied()
            .max()
            .ok_or_else(|| invalid("no wall groups"))? as usize;
        let mut new_tag = max;
        let mut generated = BTreeMap::new();
        for f in m.faces().iter().filter(|f| f.neighbour.is_none()) {
            let patch = source[f.owner % source.len()] as usize;
            if patch == 0 {
                return Err(invalid("wall patch ID must be positive"));
            }
            let (id, label) = if f.nodes.iter().all(|&i| i < base_nodes) {
                (patch, "wall")
            } else {
                let label = if f.nodes.iter().all(|&i| i >= top) {
                    "offset"
                } else {
                    "rim"
                };
                let id = *generated.entry((label, patch)).or_insert_with(|| {
                    new_tag += 1;
                    new_tag
                });
                (id, label)
            };
            out.names.insert((2, id), format!("{label}_{patch}"));
            out.elements.insert(
                out.elements.len() + 1,
                Element {
                    entity: (2, id),
                    kind: f.nodes.len() - 1,
                    nodes: f.nodes.iter().map(|i| i + 1).collect(),
                },
            );
        }
        out.names.insert((3, 1), "layer".into());
        for c in m.cells() {
            if !matches!(c.gmsh(), 4 | 6) {
                return Err(invalid("invalid layer cell"));
            }
            let region = if c.gmsh() == 4 {
                out.names.insert((3, 2), "core".into());
                2
            } else {
                1
            };
            out.elements.insert(
                out.elements.len() + 1,
                Element {
                    entity: (3, region),
                    kind: c.gmsh(),
                    nodes: c.nodes().iter().map(|i| i + 1).collect(),
                },
            );
        }
        for e in out.elements.values() {
            out.entities
                .entry(e.entity)
                .or_insert_with(|| super::model::Entity {
                    groups: vec![e.entity.1],
                    ..Default::default()
                });
            for &id in &e.nodes {
                out.nodes.entry(id).or_insert_with(|| Node {
                    xyz: m.points()[id - 1],
                    entity: e.entity,
                    param: vec![],
                });
            }
        }
        out.recompute_bounds()?;
        out.validate()?;
        Ok(out)
    }
}
