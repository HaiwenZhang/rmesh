//! Tagged mesh exchange. Entity tags are dimension-local, node and
//! element tags are global. Do not silently drop unsupported sections.
use super::{MshDocument, invalid};
use rmesh_core::Point;
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Result,
};
pub type EntityId = (usize, usize);
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Entity {
    pub groups: Vec<usize>,
    pub boundary: Vec<i64>,
    pub bbox: Vec<f64>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct Node {
    pub xyz: Point,
    pub entity: EntityId,
    pub param: Vec<f64>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct Element {
    pub entity: EntityId,
    pub kind: usize,
    pub nodes: Vec<usize>,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Model {
    pub extras: super::wire::Extras,
    pub names: BTreeMap<EntityId, String>,
    pub entities: BTreeMap<EntityId, Entity>,
    pub nodes: BTreeMap<usize, Node>,
    pub elements: BTreeMap<usize, Element>,
}
pub fn shape(k: usize) -> Result<(usize, usize)> {
    Ok(match k {
        15 => (0, 1),
        1 => (1, 2),
        2 => (2, 3),
        3 => (2, 4),
        4 => (3, 4),
        5 => (3, 8),
        6 => (3, 6),
        7 => (3, 5),
        8 => (1, 3),
        9 => (2, 6),
        11 => (3, 10),
        _ => return Err(invalid("unsupported element type")),
    })
}
impl Model {
    pub fn from_22(bytes: &[u8], dim: usize) -> Result<Self> {
        let doc = MshDocument::read(bytes, dim)?;
        let tags = doc.tags();
        if tags.has_extra_sections {
            return Err(invalid("MSH 2.2 fields are not transferable"));
        }
        let mut m = Self {
            names: tags.names.clone(),
            ..Self::default()
        };
        for e in &tags.elements {
            if e.tags.len() > 2 || e.tags.iter().any(|&t| t < 0) {
                return Err(invalid("cannot convert extended or negative element tags"));
            }
            let d = shape(e.kind)?.0;
            let phy = e.tags.first().copied().unwrap_or(0) as usize;
            let id = (
                d,
                e.tags
                    .get(1)
                    .copied()
                    .filter(|n| *n > 0)
                    .map_or(phy.max(1), |n| n as usize),
            );
            let groups = if phy == 0 { vec![] } else { vec![phy] };
            let entity = m.entities.entry(id).or_insert_with(|| Entity {
                groups: groups.clone(),
                ..Entity::default()
            });
            if entity.groups != groups {
                return Err(invalid("conflicting physical groups on one MSH 2.2 entity"));
            }
            let mut nodes = Vec::new();
            for &i in &e.nodes {
                let j = tags.node_ids[i];
                nodes.push(j);
                let node = m.nodes.entry(j).or_insert_with(|| Node {
                    xyz: doc.mesh().points()[i],
                    entity: id,
                    param: vec![],
                });
                node.entity = node.entity.min(id);
            }
            m.elements.insert(
                e.id,
                Element {
                    entity: id,
                    kind: e.kind,
                    nodes,
                },
            );
        }
        if m.nodes.len() != tags.node_ids.len() {
            return Err(invalid("unclassified nodes in 2.2 mesh"));
        }
        m.recompute_bounds()?;
        m.validate()?;
        Ok(m)
    }
    pub fn recompute_bounds(&mut self) -> Result<()> {
        let mut boxes = BTreeMap::new();
        for e in self.elements.values() {
            let (lo, hi) = boxes
                .entry(e.entity)
                .or_insert(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]));
            for n in &e.nodes {
                let p = self
                    .nodes
                    .get(n)
                    .ok_or_else(|| invalid("unknown node"))?
                    .xyz;
                for i in 0..3 {
                    lo[i] = lo[i].min(p[i]);
                    hi[i] = hi[i].max(p[i]);
                }
            }
        }
        for (key, (lo, hi)) in boxes {
            let ent = self
                .entities
                .get_mut(&key)
                .ok_or_else(|| invalid("unknown entity"))?;
            ent.bbox = lo.to_vec();
            if key.0 > 0 {
                ent.bbox.extend(hi)
            }
        }
        Ok(())
    }
    pub fn validate(&self) -> Result<()> {
        if self.nodes.is_empty() || self.elements.is_empty() {
            return Err(invalid("empty mesh"));
        }
        for (&(d, id), name) in &self.names {
            if d > 3 || id == 0 || name.contains(['\n', '\r']) {
                return Err(invalid("bad group name or tag"));
            }
        }
        for (&(d, id), e) in &self.entities {
            if d > 3
                || id == 0
                || e.groups.contains(&0)
                || e.bbox.len() != if d == 0 { 3 } else { 6 }
                || e.bbox.iter().any(|x| !x.is_finite())
            {
                return Err(invalid("bad entity"));
            }
            for &b in &e.boundary {
                if d == 0
                    || !self
                        .entities
                        .contains_key(&(d - 1, b.unsigned_abs() as usize))
                {
                    return Err(invalid("bad entity boundary reference"));
                }
            }
        }
        for (&id, n) in &self.nodes {
            if id == 0
                || !self.entities.contains_key(&n.entity)
                || (!n.param.is_empty() && n.param.len() != n.entity.0)
                || n.xyz.iter().chain(&n.param).any(|x| !x.is_finite())
            {
                return Err(invalid("invalid node or classification"));
            }
        }
        for (&id, e) in &self.elements {
            if id == 0
                || shape(e.kind)? != (e.entity.0, e.nodes.len())
                || !self.entities.contains_key(&e.entity)
                || e.nodes.iter().any(|j| !self.nodes.contains_key(j))
                || e.nodes.iter().collect::<BTreeSet<_>>().len() != e.nodes.len()
            {
                return Err(invalid("bad MSH element"));
            }
        }
        self.validate_extras()
    }
}

impl Model {
    /// Distinct region tags and patch memberships on both sides of each interface.
    pub fn regions(r: &rmesh_cdt::volume::Regions) -> Result<Self> {
        let mut m = Self::default();
        let mut group_ids = BTreeMap::new();
        for (&tag, parents) in &r.patches {
            let mut groups = vec![];
            for &(region, source) in parents {
                let new_id = group_ids.len() + 1;
                let id = *group_ids.entry((region, source)).or_insert(new_id);
                groups.push(id);
                m.names
                    .insert((2, id), format!("part_{region}_face_{source}"));
            }
            m.entities.insert(
                (2, tag as usize),
                Entity {
                    groups,
                    ..Entity::default()
                },
            );
        }
        let mesh = &r.volume.mesh;
        if r.region.len() != mesh.cells().len() {
            return Err(invalid("material count mismatch"));
        }
        for f in rmesh_topology::facets(mesh).map_err(invalid)? {
            if f.neighbour
                .is_some_and(|n| r.region[n] == r.region[f.owner])
            {
                continue;
            }
            let mut face_nodes = f.nodes.clone();
            let mut key = f.nodes.clone();
            key.sort_unstable();
            let tag = *r
                .volume
                .markers
                .get(key.as_slice())
                .ok_or_else(|| invalid("missing patch"))? as usize;
            let parents = r
                .patches
                .get(&(tag as u32))
                .ok_or_else(|| invalid("bad region parent"))?;
            if parents.first().is_none_or(|x| x.0 != r.region[f.owner]) {
                face_nodes.swap(0, 1)
            }
            m.elements.insert(
                m.elements.len() + 1,
                Element {
                    entity: (2, tag),
                    kind: 2,
                    nodes: face_nodes.iter().map(|j| j + 1).collect(),
                },
            );
        }
        for (c, &id) in mesh.cells().iter().zip(&r.region) {
            let entity = (3, id as usize);
            m.names
                .entry(entity)
                .or_insert_with(|| format!("region_{id}"));
            m.entities.entry(entity).or_insert_with(|| Entity {
                groups: vec![id as usize],
                ..Entity::default()
            });
            m.elements.insert(
                m.elements.len() + 1,
                Element {
                    entity,
                    kind: 4,
                    nodes: c.iter().map(|i| i + 1).collect(),
                },
            );
        }
        for (&tag, parents) in &r.patches {
            for (side, &(region, _)) in parents.iter().enumerate() {
                let owner = m
                    .entities
                    .get_mut(&(3, region as usize))
                    .ok_or_else(|| invalid("bad region"))?;
                owner
                    .boundary
                    .push(if side == 0 { tag as i64 } else { -(tag as i64) });
            }
        }
        for e in m.elements.values() {
            for &i in &e.nodes {
                m.nodes.entry(i).or_insert_with(|| Node {
                    xyz: mesh.points()[i - 1],
                    entity: e.entity,
                    param: vec![],
                });
            }
        }
        m.recompute_bounds()?;
        m.validate()?;
        Ok(m)
    }
}
