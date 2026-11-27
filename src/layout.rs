//! Automatic layout for the bipartite entity/reaction view.
//!
//! Node keys: `e:<entity id>` and `r:<reaction id>` (see [`ekey`] and [`rkey`]).

use crate::genes::reaction_genes;
use crate::geom::Point;
use crate::Pathway;
use std::collections::{BTreeSet, HashMap, HashSet};

pub type Layout = HashMap<String, Point>;

pub fn ekey(id: &str) -> String {
    format!("e:{id}")
}

pub fn rkey(id: &str) -> String {
    format!("r:{id}")
}

const COL_W: f32 = 130.0;
const ROW_H: f32 = 62.0;

/// Layered layout (left → right along the reaction direction) with barycenter ordering.
/// KGML maps keep their original coordinates.
pub fn auto_layout(p: &Pathway) -> Layout {
    // coordinates stored in the file (KGML, GPML, ...) take precedence over the automatic layout
    if let Some(l) = file_layout(p) {
        return l;
    }
    layered_layout(p)
}

fn file_layout(p: &Pathway) -> Option<Layout> {
    let has_coords = p
        .entities
        .iter()
        .any(|e| e.graphics.as_ref().is_some_and(|g| g.x != 0.0 || g.y != 0.0));
    if !has_coords {
        return None;
    }
    let mut l = Layout::new();
    for e in &p.entities {
        if let Some(g) = &e.graphics {
            l.insert(ekey(&e.id), Point::new(g.x as f32, g.y as f32));
        }
    }
    // reactions sit at the centroid of their substrates and products
    for r in &p.reactions {
        let pts: Vec<Point> = r.reactants.iter().chain(&r.products).filter_map(|s| l.get(&ekey(&s.entity)).copied()).collect();
        if !pts.is_empty() {
            let c = pts.iter().fold(Point::ZERO, |a, p| a + *p) / pts.len() as f32;
            l.insert(rkey(&r.id), Point::new(c.x, c.y));
        }
    }
    place_missing(p, &mut l, &HashMap::new(), Point::ZERO);
    Some(l)
}

fn layered_layout(p: &Pathway) -> Layout {
    let n_r = p.reactions.len();
    let max_level = (2 * n_r).clamp(1, 24);

    let participants: HashSet<&str> = p
        .reactions
        .iter()
        .flat_map(|r| r.reactants.iter().chain(&r.products))
        .map(|s| s.entity.as_str())
        .collect();

    // entity levels / reaction levels
    let mut el: HashMap<&str, usize> = p.entities.iter().map(|e| (e.id.as_str(), 0)).collect();
    let mut rl = vec![0usize; n_r];
    for _ in 0..max_level + 1 {
        let mut changed = false;
        for (j, r) in p.reactions.iter().enumerate() {
            let lvl = r
                .reactants
                .iter()
                .map(|s| el.get(s.entity.as_str()).copied().unwrap_or(0))
                .max()
                .unwrap_or(0);
            if lvl != rl[j] {
                rl[j] = lvl;
                changed = true;
            }
            for s in &r.products {
                if let Some(v) = el.get_mut(s.entity.as_str()) {
                    let want = (lvl + 1).min(max_level);
                    if *v < want {
                        *v = want;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }

    // cycles push every level to the limit: a layered drawing is useless then
    if el.values().any(|&v| v >= max_level) && p.reactions.len() > 3 {
        return force_layout(p);
    }

    // slots: entities at 2*level, reactions (and their modifiers) at 2*level+1
    let mut slot_of: HashMap<String, usize> = HashMap::new();
    for e in &p.entities {
        if participants.contains(e.id.as_str()) {
            slot_of.insert(ekey(&e.id), 2 * el[e.id.as_str()]);
        }
    }
    for (j, r) in p.reactions.iter().enumerate() {
        slot_of.insert(rkey(&r.id), 2 * rl[j] + 1);
    }
    let rule_genes: Vec<Vec<String>> = p.reactions.iter().map(|r| reaction_genes(p, r)).collect();
    for (j, r) in p.reactions.iter().enumerate() {
        for m in r.modifiers.iter().chain(&rule_genes[j]) {
            slot_of.entry(ekey(m)).or_insert(2 * rl[j] + 1);
        }
    }
    // entities linked by relations (e.g. gene ↔ enzyme) go one column left of their partner
    for rel in &p.relations {
        for (a, b) in [(&rel.from, &rel.to), (&rel.to, &rel.from)] {
            let (ka, kb) = (ekey(a), ekey(b));
            if !slot_of.contains_key(&ka) {
                if let Some(&sb) = slot_of.get(&kb) {
                    slot_of.insert(ka, sb.saturating_sub(1));
                }
            }
        }
    }
    for e in &p.entities {
        slot_of.entry(ekey(&e.id)).or_insert(0);
    }

    // adjacency
    let mut adj: HashMap<String, Vec<String>> = HashMap::new();
    for (j, r) in p.reactions.iter().enumerate() {
        let rk = rkey(&r.id);
        let others = r
            .reactants
            .iter()
            .map(|s| &s.entity)
            .chain(r.products.iter().map(|s| &s.entity))
            .chain(r.modifiers.iter())
            .chain(rule_genes[j].iter());
        for o in others {
            let ek = ekey(o);
            adj.entry(rk.clone()).or_default().push(ek.clone());
            adj.entry(ek).or_default().push(rk.clone());
        }
    }
    for rel in &p.relations {
        let (a, b) = (ekey(&rel.from), ekey(&rel.to));
        adj.entry(a.clone()).or_default().push(b.clone());
        adj.entry(b).or_default().push(a);
    }

    let n_slots = slot_of.values().copied().max().unwrap_or(0) + 1;
    let mut columns: Vec<Vec<String>> = vec![Vec::new(); n_slots];
    let ordered: BTreeSet<&String> = slot_of.keys().collect();
    for k in ordered {
        columns[slot_of[k]].push(k.clone());
    }

    let mut ypos: HashMap<String, f32> = HashMap::new();
    let assign = |col: &Vec<String>, ypos: &mut HashMap<String, f32>| {
        let h = col.len() as f32;
        for (i, k) in col.iter().enumerate() {
            ypos.insert(k.clone(), (i as f32 - (h - 1.0) / 2.0) * ROW_H);
        }
    };
    for col in &columns {
        assign(col, &mut ypos);
    }
    for sweep in 0..6 {
        let order: Vec<usize> = if sweep % 2 == 0 { (0..n_slots).collect() } else { (0..n_slots).rev().collect() };
        for s in order {
            let col = &mut columns[s];
            let mut keyed: Vec<(f32, String)> = col
                .iter()
                .map(|k| {
                    let ys: Vec<f32> = adj
                        .get(k)
                        .map(|v| v.iter().filter(|o| slot_of.get(*o) != Some(&s)).filter_map(|o| ypos.get(o).copied()).collect())
                        .unwrap_or_default();
                    let bc = if ys.is_empty() { ypos[k] } else { ys.iter().sum::<f32>() / ys.len() as f32 };
                    (bc, k.clone())
                })
                .collect();
            keyed.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            *col = keyed.into_iter().map(|(_, k)| k).collect();
            assign(col, &mut ypos);
        }
    }

    let mut out = Layout::new();
    for (s, col) in columns.iter().enumerate() {
        for k in col {
            out.insert(k.clone(), Point::new(s as f32 * COL_W * 0.62, ypos[k]));
        }
    }
    // genes / enzymes that are not part of the stoichiometry sit in a stack above their reaction
    let mut stacked: HashSet<String> = HashSet::new();
    for (j, r) in p.reactions.iter().enumerate() {
        let Some(&rp) = out.get(&rkey(&r.id)) else { continue };
        let mut k = 0.0f32;
        for m in r.modifiers.iter().chain(&rule_genes[j]) {
            if participants.contains(m.as_str()) || !stacked.insert(ekey(m)) {
                continue;
            }
            k += 1.0;
            out.insert(ekey(m), Point::new(rp.x, rp.y - 26.0 - 20.0 * k));
        }
    }
    out
}

/// Force-directed layout (Fruchterman–Reingold) for networks with cycles. Deterministic.
fn force_layout(p: &Pathway) -> Layout {
    let mut keys: Vec<String> = Vec::new();
    let mut idx: HashMap<String, usize> = HashMap::new();
    let add = |k: String, keys: &mut Vec<String>, idx: &mut HashMap<String, usize>| {
        if !idx.contains_key(&k) {
            idx.insert(k.clone(), keys.len());
            keys.push(k);
        }
    };
    let mut edges: BTreeSet<(usize, usize)> = BTreeSet::new();
    for r in &p.reactions {
        let rk = rkey(&r.id);
        add(rk.clone(), &mut keys, &mut idx);
        for s in r.reactants.iter().chain(&r.products) {
            add(ekey(&s.entity), &mut keys, &mut idx);
            edges.insert((idx[&rk], idx[&ekey(&s.entity)]));
        }
        for m in r.modifiers.iter() {
            add(ekey(m), &mut keys, &mut idx);
            edges.insert((idx[&rk], idx[&ekey(m)]));
        }
    }
    for e in &p.entities {
        add(ekey(&e.id), &mut keys, &mut idx);
    }
    let n = keys.len();
    let mut deg = vec![0usize; n];
    for &(a, b) in &edges {
        deg[a] += 1;
        deg[b] += 1;
    }
    let k = 75.0f32;
    let radius = (n as f32).sqrt() * k * 0.6;
    let mut pos: Vec<Point> = (0..n)
        .map(|i| {
            let a = i as f32 / n as f32 * std::f32::consts::TAU * 3.0 + (i % 7) as f32;
            let r = radius * (0.3 + 0.7 * ((i * 37 % n) as f32 / n as f32));
            Point::new(a.cos() * r, a.sin() * r)
        })
        .collect();
    let iters = if n > 800 { 60 } else { 260 };
    for it in 0..iters {
        let temp = radius * 0.12 * (1.0 - it as f32 / iters as f32) + 1.0;
        let mut disp = vec![Point::ZERO; n];
        for i in 0..n {
            for j in i + 1..n {
                let d = pos[i] - pos[j];
                let len = d.length().max(0.5);
                let f = k * k / len;
                let v = d / len * f;
                disp[i] += v;
                disp[j] -= v;
            }
        }
        for &(a, b) in &edges {
            let d = pos[a] - pos[b];
            let len = d.length().max(0.5);
            // hubs (ATP, NADH, CO2 …) pull less so that they do not collapse the picture
            let w = 1.0 / ((deg[a].max(deg[b]) as f32) / 3.0).max(1.0).sqrt();
            let f = len * len / k * w;
            let v = d / len * f;
            disp[a] -= v;
            disp[b] += v;
        }
        for i in 0..n {
            let l = disp[i].length().max(0.01);
            pos[i] += disp[i] / l * l.min(temp);
        }
    }
    let mut out = Layout::new();
    for (i, key) in keys.iter().enumerate() {
        out.insert(key.clone(), pos[i]);
    }
    out
}

/// Drop stale keys and give new nodes a sensible position (next to their neighbours).
pub fn place_missing(p: &Pathway, layout: &mut Layout, spawn: &HashMap<String, Point>, fallback: Point) {
    let valid: HashSet<String> = p
        .entities
        .iter()
        .map(|e| ekey(&e.id))
        .chain(p.reactions.iter().map(|r| rkey(&r.id)))
        .collect();
    layout.retain(|k, _| valid.contains(k));

    let neighbours = |key: &str| -> Vec<String> {
        let mut v = Vec::new();
        if let Some(id) = key.strip_prefix("e:") {
            for r in &p.reactions {
                let uses = r.reactants.iter().chain(&r.products).any(|s| s.entity == id) || r.modifiers.iter().any(|m| m == id) || reaction_genes(p, r).iter().any(|g| g == id);
                if uses {
                    v.push(rkey(&r.id));
                }
            }
            for rel in &p.relations {
                if rel.from == id {
                    v.push(ekey(&rel.to));
                } else if rel.to == id {
                    v.push(ekey(&rel.from));
                }
            }
        } else if let Some(id) = key.strip_prefix("r:") {
            if let Some(r) = p.reaction(id) {
                for s in r.reactants.iter().chain(&r.products) {
                    v.push(ekey(&s.entity));
                }
                for m in r.modifiers.iter().chain(&reaction_genes(p, r)) {
                    v.push(ekey(m));
                }
            }
        }
        v
    };

    let mut keys: Vec<String> = p.entities.iter().map(|e| ekey(&e.id)).collect();
    keys.extend(p.reactions.iter().map(|r| rkey(&r.id)));
    let mut spawned = 0.0f32;
    for k in keys {
        if layout.contains_key(&k) {
            continue;
        }
        if let Some(pos) = spawn.get(&k) {
            layout.insert(k, *pos);
            continue;
        }
        let pts: Vec<Point> = neighbours(&k).iter().filter_map(|n| layout.get(n).copied()).collect();
        let pos = if pts.is_empty() {
            spawned += 1.0;
            fallback + Point::new(spawned * 20.0, spawned * 20.0)
        } else {
            let c = pts.iter().fold(Point::ZERO, |a, p| a + *p) / pts.len() as f32;
            Point::new(c.x + 70.0, c.y + 55.0)
        };
        layout.insert(k, pos);
    }
}

/// Does the dominant flow (substrates → products) of the layout run top → bottom?
pub fn flow_is_vertical(p: &Pathway, layout: &Layout) -> bool {
    let centroid = |ids: &[crate::StoichRef]| -> Option<Point> {
        let pts: Vec<Point> = ids.iter().filter_map(|s| layout.get(&ekey(&s.entity)).copied()).collect();
        (!pts.is_empty()).then(|| pts.iter().fold(Point::ZERO, |a, p| a + *p) / pts.len() as f32)
    };
    let (mut dx, mut dy) = (0.0f32, 0.0f32);
    for r in &p.reactions {
        if let (Some(a), Some(b)) = (centroid(&r.reactants), centroid(&r.products)) {
            dx += (b.x - a.x).abs();
            dy += (b.y - a.y).abs();
        }
    }
    dy >= dx
}

/// Turn the layout by 90° so that the flow runs vertically (`vertical == true`, top → bottom) or
/// horizontally (left → right). Returns `false` if it already did.
pub fn align(p: &Pathway, layout: &mut Layout, vertical: bool) -> bool {
    if flow_is_vertical(p, layout) == vertical {
        return false;
    }
    for pos in layout.values_mut() {
        // (x, y) -> (-y, x) turns left → right into top → bottom, (x, y) -> (y, -x) the opposite
        *pos = if vertical { Point::new(-pos.y, pos.x) } else { Point::new(pos.y, -pos.x) };
    }
    true
}
