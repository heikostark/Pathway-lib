//! GML (Graph Modelling Language) writer, readable by Cytoscape, Gephi, yEd, NetworkX, igraph
//! and others. Write only.
//!
//! GML needs integer node ids, so every node gets a number and keeps the pathway id in the
//! `label` key (which is also what NetworkX uses as node name). The display name is stored in
//! `name`. Strings are written 7-bit clean (`&#...;` entities for non-ASCII characters), booleans
//! as `0`/`1`. Nodes with layout information get a `graphics [ x y w h ]` block.

use crate::error::Result;
use crate::export::{Attr, ExGraph, GraphOptions, build};
use crate::model::Pathway;
use std::fmt::Write;
use std::path::Path;

fn string(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("&quot;"),
            '&' => out.push_str("&amp;"),
            c if c.is_ascii() && !c.is_ascii_control() => out.push(c),
            c if c == '\n' || c == '\t' || !c.is_control() => {
                let _ = write!(out, "&#{};", c as u32);
            }
            _ => {}
        }
    }
    out.push('"');
    out
}

fn real(v: f64) -> String {
    let mut s = format!("{v:?}");
    if !s.contains('.') {
        match s.find(['e', 'E']) {
            Some(i) => s.insert_str(i, ".0"),
            None => s.push_str(".0"),
        }
    }
    s
}

fn value(a: &Attr) -> String {
    match a {
        Attr::Str(s) => string(s),
        Attr::Real(v) => real(*v),
        Attr::Int(v) => v.to_string(),
        Attr::Bool(b) => (*b as u8).to_string(),
    }
}

fn render(g: &ExGraph, creator: &str) -> String {
    let mut o = String::new();
    let _ = writeln!(o, "Creator {}", string(creator));
    o.push_str("graph [\n  directed 1\n");
    // parallel edges (several reactions between the same two species) make it a multigraph
    let mut pairs = std::collections::HashSet::new();
    if g.edges.iter().any(|e| !pairs.insert((e.source, e.target))) {
        o.push_str("  multigraph 1\n");
    }
    for (k, a) in &g.attrs {
        // `label` is the display label of the whole graph, `name` is already present
        let _ = writeln!(o, "  {k} {}", value(a));
    }
    for (i, n) in g.nodes.iter().enumerate() {
        let _ = writeln!(o, "  node [\n    id {i}\n    label {}", string(&n.id));
        let mut gfx = Vec::new();
        for (k, a) in &n.attrs {
            match *k {
                "x" | "y" | "width" | "height" => gfx.push((*k, a)),
                _ => {
                    let _ = writeln!(o, "    {k} {}", value(a));
                }
            }
        }
        if !gfx.is_empty() {
            o.push_str("    graphics [\n");
            for (k, a) in gfx {
                let key = match k {
                    "width" => "w",
                    "height" => "h",
                    k => k,
                };
                let _ = writeln!(o, "      {key} {}", value(a));
            }
            o.push_str("    ]\n");
        }
        o.push_str("  ]\n");
    }
    for e in &g.edges {
        let _ = writeln!(o, "  edge [\n    source {}\n    target {}", e.source, e.target);
        for (k, a) in &e.attrs {
            let _ = writeln!(o, "    {k} {}", value(a));
        }
        o.push_str("  ]\n");
    }
    o.push_str("]\n");
    o
}

/// Bipartite entity/reaction graph with default options.
pub fn write_string(p: &Pathway) -> Result<String> {
    write_string_with(p, &GraphOptions::default())
}

pub fn write_string_with(p: &Pathway, options: &GraphOptions) -> Result<String> {
    Ok(render(&build(p, options), concat!("pathwaykit ", env!("CARGO_PKG_VERSION"))))
}

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}

pub fn write_file_with(p: &Pathway, path: impl AsRef<Path>, options: &GraphOptions) -> Result<()> {
    std::fs::write(path, write_string_with(p, options)?)?;
    Ok(())
}
