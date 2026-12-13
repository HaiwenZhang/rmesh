//! Independent rigid assemblies and exactly axis-aligned planar contacts.
use super::*;
type Body = Vec<(Triangle, u32)>;
type Bounds = [Point; 2];

/// Split bodies at strict coordinate gaps. A group that may intersect or
/// contain another body is always processed jointly.
pub fn partition_components(
    mut points: Vec<Point>,
    bodies: &[Body],
    budget: usize,
) -> Result<Regions> {
    if bodies.is_empty() || bodies.len() > i32::MAX as usize {
        return Err("bad body count");
    }
    check_points(&points, false)?;
    let mut boxes = vec![];
    let mut used = BTreeSet::new();
    for body in bodies {
        if body.is_empty() {
            return Err("empty body");
        }
        let mut b = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for &(t, _) in body {
            for i in t {
                let p = points.get(i).ok_or("missing point")?;
                used.insert(i);
                for (j, &x) in p.iter().enumerate() {
                    b[0][j] = b[0][j].min(x);
                    b[1][j] = b[1][j].max(x);
                }
            }
        }
        boxes.push(b)
    }
    if used.len() != points.len() {
        return Err("unused assembly point");
    }
    let mut work = vec![(0..bodies.len()).collect::<Vec<_>>()];
    let mut groups = vec![];
    while let Some(mut ids) = work.pop() {
        let mut split = false;
        for d in [0, 1, 2] {
            ids.sort_by(|&a, &b| boxes[a][0][d].total_cmp(&boxes[b][0][d]));
            let mut high = f64::NEG_INFINITY;
            let mut first = 0;
            for (k, &i) in ids.iter().enumerate() {
                if k > 0 && boxes[i][0][d] > high {
                    work.push(ids[first..k].to_vec());
                    first = k;
                    split = true;
                }
                high = high.max(boxes[i][1][d]);
            }
            if split {
                work.push(ids[first..].to_vec());
                break;
            }
        }
        if !split {
            ids.sort_unstable();
            groups.push(ids)
        }
    }
    groups.sort_by_key(|ids| ids[0]);
    let mut region = vec![];
    let mut cells = vec![];
    let mut patches = BTreeMap::new();
    let mut markers = Markers::new();
    let mut stats = Stats::default();
    for ids in groups {
        let mut map = BTreeMap::new();
        let mut global = vec![];
        let mut pieces: Vec<Body> = ids
            .iter()
            .map(|&i| {
                bodies[i]
                    .iter()
                    .map(|&(t, tag)| {
                        (
                            t.map(|j| {
                                *map.entry(j).or_insert_with(|| {
                                    global.push(j);
                                    global.len() - 1
                                })
                            }),
                            tag,
                        )
                    })
                    .collect()
            })
            .collect();
        let mut local: Vec<_> = global.iter().map(|&j| points[j]).collect();
        let bounds: Vec<_> = ids.iter().map(|&j| boxes[j]).collect();
        let remaining = budget
            .checked_sub(stats.added())
            .ok_or("assembly budget exhausted")?;
        let original = local.len();
        if ids.len() > 1 {
            align_boxes(&mut local, &mut pieces, &bounds, remaining)?;
        }
        let extra = local.len() - original;
        let r = partition(local, &pieces, remaining - extra)?;
        stats.face_splits += extra + r.volume.stats.face_splits;
        stats.edge_splits += r.volume.stats.edge_splits;
        stats.adaptive += r.volume.stats.adaptive;
        for &p in &r.volume.mesh.points()[original..] {
            global.push(points.len());
            points.push(p)
        }
        let tag_base = patches.len() as u32;
        let link = |id: u32| ids[id as usize - 1] as u32 + 1;
        for (id, parents) in r.patches {
            patches.insert(
                tag_base + id,
                parents
                    .into_iter()
                    .map(|(part, k)| (link(part), k))
                    .collect(),
            );
        }
        for (t, tag) in r.volume.markers {
            markers.insert(key(t.map(|i| global[i])), tag_base + tag);
        }
        cells.extend(r.volume.mesh.cells().iter().map(|t| t.map(|i| global[i])));
        region.extend(r.region.into_iter().map(link));
    }
    let mesh = TetMesh::new(points, cells)?;
    Ok(Regions {
        volume: Volume {
            mesh,
            markers,
            stats,
        },
        region,
        patches,
    })
}

// Only replace a verified 8-corner block with two triangles per source face.
// Extend all contact cuts around the block so that edges stay conforming.
fn align_boxes(
    p: &mut Vec<Point>,
    parts: &mut [Body],
    boxes: &[Bounds],
    budget: usize,
) -> Result<()> {
    let mut tags = vec![];
    for (body, b) in parts.iter().zip(boxes) {
        if body.len() != 12 {
            return Ok(());
        }
        let mut sides = [vec![], vec![], vec![], vec![], vec![], vec![]];
        let mut local = BTreeMap::new();
        let mut corners = vec![];
        let mut faces = vec![];
        for &(t, id) in body {
            let Some(k) = (0..6).find(|k| t.iter().all(|&i| p[i][k / 2] == b[k % 2][k / 2])) else {
                return Ok(());
            };
            sides[k].push(id);
            let tr = t.map(|i| {
                *local.entry(i).or_insert_with(|| {
                    corners.push(p[i]);
                    corners.len() - 1
                })
            });
            faces.push((tr, id));
        }
        if corners.len() != 8
            || corners
                .iter()
                .any(|x| (0..3).any(|d| x[d] != b[0][d] && x[d] != b[1][d]))
            || sides.iter().any(|s| s.len() != 2 || s[0] != s[1])
        {
            return Ok(());
        }
        Surface::new(corners, faces)?;
        tags.push(sides.map(|s| s[0]));
    }
    let levels: [Vec<f64>; 3] = std::array::from_fn(|d| {
        let mut v: Vec<_> = boxes.iter().flatten().map(|x| x[d]).collect();
        v.sort_by(f64::total_cmp);
        v.dedup();
        v
    });
    let code = |q: Point| q.map(|x| if x == 0. { 0 } else { x.to_bits() });
    let mut lookup: BTreeMap<_, _> = p.iter().enumerate().map(|(i, &q)| (code(q), i)).collect();
    let limit = p.len().saturating_add(budget);
    for ((body, b), tag) in parts.iter_mut().zip(boxes).zip(tags) {
        let grid: [Vec<_>; 3] = std::array::from_fn(|d| {
            levels[d]
                .iter()
                .copied()
                .filter(|&x| x >= b[0][d] && x <= b[1][d])
                .collect()
        });
        body.clear();
        for (k, id) in tag.into_iter().enumerate() {
            let d = k / 2;
            let a = (d + 1) % 3;
            let c = (d + 2) % 3;
            for u in grid[a].windows(2) {
                for v in grid[c].windows(2) {
                    let mut quad = [0; 4];
                    for (i, (x, y)) in [(0, 0), (1, 0), (1, 1), (0, 1)].into_iter().enumerate() {
                        let mut q = b[k % 2];
                        q[a] = u[x];
                        q[c] = v[y];
                        quad[i] = *lookup.entry(code(q)).or_insert_with(|| {
                            p.push(q);
                            p.len() - 1
                        });
                        if p.len() > limit {
                            return Err("contact subdivision exhausted budget");
                        }
                    }
                    let [w, x, y, z] = quad;
                    body.extend([([w, x, y], id), ([w, y, z], id)]);
                }
            }
        }
    }
    Ok(())
}
