//! Interior facets appear once, wound outward from the owner.
use rmesh_core::{Mesh, Result};
use std::collections::BTreeMap;
#[derive(Clone, Debug)]
pub struct Face {
    pub nodes: Vec<usize>,
    pub owner: usize,
    pub neighbour: Option<usize>,
}
pub fn facets<const N: usize>(mesh: &Mesh<N>) -> Result<Vec<Face>> {
    let mut map = BTreeMap::<Vec<usize>, Face>::new();
    for (owner, c) in mesh.cells().iter().enumerate() {
        for skip in 0..N {
            let mut nodes = c.to_vec();
            nodes.remove(skip);
            if skip % 2 == 1 {
                nodes.swap(0, 1)
            }
            let mut key = nodes.clone();
            key.sort_unstable();
            if let Some(face) = map.get_mut(&key) {
                if face.neighbour.is_some() {
                    return Err("non-manifold facet");
                }
                let same = if N == 3 {
                    nodes == face.nodes
                } else {
                    (0..3).any(|i| nodes[0] == face.nodes[i] && nodes[1] == face.nodes[(i + 1) % 3])
                };
                if same {
                    return Err("inconsistent facet orientation");
                }
                face.neighbour = Some(owner);
            } else {
                map.insert(
                    key,
                    Face {
                        nodes,
                        owner,
                        neighbour: None,
                    },
                );
            }
        }
    }
    Ok(map.into_values().collect())
}
