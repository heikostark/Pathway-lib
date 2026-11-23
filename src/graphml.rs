//! GraphML writer (<http://graphml.graphdrawing.org/>), readable by Cytoscape, Gephi, yEd,
//! NetworkX, igraph and others. Write only.
//!
//! The graph is directed. Node ids are the entity / reaction ids of the pathway; all further
//! information (name, type, compartment, formula, flux bounds, gene rule, coordinates, ...) is
//! stored in `<data>` attributes declared with `<key>`. Which attributes exist is described in
//! [`crate::export`] and in the documentation.

use crate::error::Result;
use crate::export::{Attr, ExGraph, GraphOptions, build};
use crate::model::Pathway;
use crate::xml::Element;
use std::path::Path;

const NS: &str = "http://graphml.graphdrawing.org/xmlns";

fn type_name(a: &Attr) -> &'static str {
    match a {
        Attr::Str(_) => "string",
        Attr::Real(_) => "double",
        Attr::Int(_) => "long",
        Attr::Bool(_) => "boolean",
    }
}

fn text(a: &Attr) -> String {
    match a {
        Attr::Str(s) => s.chars().filter(|c| !c.is_control() || matches!(c, '\n' | '\t')).collect(),
        Attr::Real(v) => format!("{v}"),
        Attr::Int(v) => v.to_string(),
        Attr::Bool(b) => b.to_string(),
    }
}

fn render(g: &ExGraph) -> Result<String> {
    // key declarations in order of first use; (scope, name) → key id
    let mut keys: Vec<(&'static str, &'static str, &'static str)> = Vec::new();
    let mut declare = |scope: &'static str, name: &'static str, a: &Attr| {
        match keys.iter().find(|k| k.0 == scope && k.1 == name) {
            None => keys.push((scope, name, type_name(a))),
            // conflicting types for the same attribute: fall back to string
            Some(k) if k.2 != type_name(a) => {
                let i = keys.iter().position(|x| x.0 == k.0 && x.1 == k.1).unwrap();
                keys[i].2 = "string";
            }
            _ => {}
        }
    };
    for (n, a) in &g.attrs {
        declare("graph", n, a);
    }
    for n in &g.nodes {
        for (k, a) in &n.attrs {
            declare("node", k, a);
        }
    }
    for e in &g.edges {
        for (k, a) in &e.attrs {
            declare("edge", k, a);
        }
    }
    let key_id = |scope: &str, name: &str| keys.iter().position(|k| k.0 == scope && k.1 == name).map(|i| format!("d{i}")).unwrap_or_default();

    let mut root = Element::new("graphml").with_attr("xmlns", NS);
    for (i, (scope, name, ty)) in keys.iter().enumerate() {
        root.push(Element::new("key").with_attr("id", format!("d{i}")).with_attr("for", *scope).with_attr("attr.name", *name).with_attr("attr.type", *ty));
    }
    let mut graph = Element::new("graph").with_attr("id", "G").with_attr("edgedefault", "directed");
    for (n, a) in &g.attrs {
        graph.push(Element::new("data").with_attr("key", key_id("graph", n)).with_text(text(a)));
    }
    for n in &g.nodes {
        let mut el = Element::new("node").with_attr("id", n.id.clone());
        for (k, a) in &n.attrs {
            el.push(Element::new("data").with_attr("key", key_id("node", k)).with_text(text(a)));
        }
        graph.push(el);
    }
    for (i, e) in g.edges.iter().enumerate() {
        let mut el = Element::new("edge").with_attr("id", format!("e{i}")).with_attr("source", g.nodes[e.source].id.clone()).with_attr("target", g.nodes[e.target].id.clone());
        for (k, a) in &e.attrs {
            el.push(Element::new("data").with_attr("key", key_id("edge", k)).with_text(text(a)));
        }
        graph.push(el);
    }
    root.push(graph);
    root.to_document()
}

/// Bipartite entity/reaction graph with default options.
pub fn write_string(p: &Pathway) -> Result<String> {
    write_string_with(p, &GraphOptions::default())
}

pub fn write_string_with(p: &Pathway, options: &GraphOptions) -> Result<String> {
    render(&build(p, options))
}

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}

pub fn write_file_with(p: &Pathway, path: impl AsRef<Path>, options: &GraphOptions) -> Result<()> {
    std::fs::write(path, write_string_with(p, options)?)?;
    Ok(())
}
