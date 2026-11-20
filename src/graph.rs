//! Graph views on a pathway (built on `petgraph`) and simple topological analyses.

use crate::model::*;
use petgraph::algo::{astar, tarjan_scc};
use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::unionfind::UnionFind;
use petgraph::visit::EdgeRef;
use std::collections::{BTreeSet, HashMap, HashSet};

/// Node of the bipartite entity/reaction graph.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Node {
    Entity(String),
    Reaction(String),
}

/// Edge kind of the bipartite graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Edge {
    Substrate,
    Product,
    Modifier,
}

/// Bipartite directed graph: `entity → reaction` (substrate / modifier) and
/// `reaction → entity` (product). Reversible reactions get the opposite edges as well.
pub fn bipartite_graph(p: &Pathway) -> DiGraph<Node, Edge> {
    let mut g = DiGraph::new();
    let mut idx: HashMap<&str, NodeIndex> = HashMap::new();
    for e in &p.entities {
        idx.insert(&e.id, g.add_node(Node::Entity(e.id.clone())));
    }
    for r in &p.reactions {
        let rn = g.add_node(Node::Reaction(r.id.clone()));
        for s in &r.reactants {
            if let Some(&n) = idx.get(s.entity.as_str()) {
                g.add_edge(n, rn, Edge::Substrate);
                if r.reversible {
                    g.add_edge(rn, n, Edge::Product);
                }
            }
        }
        for s in &r.products {
            if let Some(&n) = idx.get(s.entity.as_str()) {
                g.add_edge(rn, n, Edge::Product);
                if r.reversible {
                    g.add_edge(n, rn, Edge::Substrate);
                }
            }
        }
        for m in &r.modifiers {
            if let Some(&n) = idx.get(m.as_str()) {
                g.add_edge(n, rn, Edge::Modifier);
            }
        }
    }
    g
}

/// Species graph: an edge `a → b` (weight = reaction id) for every reaction that consumes `a`
/// and produces `b`. Entities listed in `ignore` (e.g. currency metabolites like ATP, H2O)
/// are left out, which usually gives much more meaningful paths.
pub fn species_graph(p: &Pathway, ignore: &[&str]) -> (DiGraph<String, String>, HashMap<String, NodeIndex>) {
    let skip: HashSet<&str> = ignore.iter().copied().collect();
    let mut g = DiGraph::new();
    let mut idx = HashMap::new();
    for e in p.entities.iter().filter(|e| !skip.contains(e.id.as_str())) {
        idx.insert(e.id.clone(), g.add_node(e.id.clone()));
    }
    let link = |g: &mut DiGraph<String, String>, a: &str, b: &str, r: &str| {
        if let (Some(&x), Some(&y)) = (idx.get(a), idx.get(b)) {
            if x != y && !g.edges_connecting(x, y).any(|e| e.weight() == r) {
                g.add_edge(x, y, r.to_string());
            }
        }
    };
    for r in &p.reactions {
        for s in &r.reactants {
            for t in &r.products {
                link(&mut g, &s.entity, &t.entity, &r.id);
                if r.reversible {
                    link(&mut g, &t.entity, &s.entity, &r.id);
                }
            }
        }
    }
    (g, idx)
}

/// Shortest path (fewest reactions) between two entities as a list of `(entity, via_reaction)`;
/// the first element carries no reaction.
pub fn shortest_path(p: &Pathway, from: &str, to: &str, ignore: &[&str]) -> Option<Vec<(String, Option<String>)>> {
    let (g, idx) = species_graph(p, ignore);
    let (&a, &b) = (idx.get(from)?, idx.get(to)?);
    let (_, path) = astar(&g, a, |n| n == b, |_| 1usize, |_| 0usize)?;
    let mut out = Vec::new();
    for (i, n) in path.iter().enumerate() {
        let via = (i > 0).then(|| {
            g.edges_connecting(path[i - 1], *n).next().map(|e| e.weight().clone()).unwrap_or_default()
        });
        out.push((g[*n].clone(), via));
    }
    Some(out)
}

/// Weakly connected components of the bipartite graph, reported as sets of entity ids
/// (largest first). Entities taking part in no reaction form singleton components.
pub fn connected_components(p: &Pathway) -> Vec<Vec<String>> {
    let g = bipartite_graph(p);
    let mut uf = UnionFind::<usize>::new(g.node_count());
    for e in g.edge_references() {
        uf.union(e.source().index(), e.target().index());
    }
    let mut groups: HashMap<usize, BTreeSet<String>> = HashMap::new();
    for n in g.node_indices() {
        if let Node::Entity(id) = &g[n] {
            groups.entry(uf.find(n.index())).or_default().insert(id.clone());
        }
    }
    let mut out: Vec<Vec<String>> = groups.into_values().map(|s| s.into_iter().collect()).collect();
    out.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
    out
}

/// Cycles (strongly connected components with more than one entity) in the species graph.
pub fn cycles(p: &Pathway, ignore: &[&str]) -> Vec<Vec<String>> {
    let (g, _) = species_graph(p, ignore);
    let mut out: Vec<Vec<String>> = tarjan_scc(&g)
        .into_iter()
        .filter(|c| c.len() > 1)
        .map(|c| {
            let mut v: Vec<String> = c.into_iter().map(|n| g[n].clone()).collect();
            v.sort();
            v
        })
        .collect();
    out.sort();
    out
}

/// Network expansion ("scope"): starting from `seeds`, repeatedly fire every reaction whose
/// reactants are all available. Returns `(reachable entities, fired reactions)`.
/// Reversible reactions may fire in both directions.
pub fn scope(p: &Pathway, seeds: &[&str]) -> (BTreeSet<String>, BTreeSet<String>) {
    let mut have: BTreeSet<String> = seeds.iter().map(|s| s.to_string()).collect();
    let mut fired: BTreeSet<String> = BTreeSet::new();
    loop {
        let mut changed = false;
        for r in &p.reactions {
            let dirs: &[bool] = if r.reversible { &[true, false] } else { &[true] };
            for &forward in dirs {
                let (from, to) = if forward { (&r.reactants, &r.products) } else { (&r.products, &r.reactants) };
                if !from.is_empty() && from.iter().all(|s| have.contains(&s.entity)) {
                    for t in to {
                        changed |= have.insert(t.entity.clone());
                    }
                    changed |= fired.insert(r.id.clone());
                }
            }
        }
        if !changed {
            break;
        }
    }
    (have, fired)
}

/// Metabolites that are only produced or only consumed (taking reversibility into account),
/// excluding boundary species. Returns `(only_produced, only_consumed)`.
pub fn dead_ends(p: &Pathway) -> (Vec<String>, Vec<String>) {
    let mut produced: HashSet<&str> = HashSet::new();
    let mut consumed: HashSet<&str> = HashSet::new();
    for r in &p.reactions {
        for s in &r.reactants {
            consumed.insert(&s.entity);
            if r.reversible {
                produced.insert(&s.entity);
            }
        }
        for s in &r.products {
            produced.insert(&s.entity);
            if r.reversible {
                consumed.insert(&s.entity);
            }
        }
    }
    let mut only_produced = Vec::new();
    let mut only_consumed = Vec::new();
    for e in p.entities.iter().filter(|e| !e.boundary && e.kind == EntityKind::Compound) {
        match (produced.contains(e.id.as_str()), consumed.contains(e.id.as_str())) {
            (true, false) => only_produced.push(e.id.clone()),
            (false, true) => only_consumed.push(e.id.clone()),
            _ => {}
        }
    }
    (only_produced, only_consumed)
}
