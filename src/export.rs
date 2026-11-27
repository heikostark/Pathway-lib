//! Format-independent graph description used by the GraphML and GML writers.
//!
//! A pathway can be exported in two shapes:
//! * [`GraphKind::Bipartite`] (default): entity nodes and reaction nodes, with edges
//!   `substrate → reaction → product` and `modifier → reaction`; nothing is lost.
//! * [`GraphKind::Species`]: only entity nodes, one edge per substrate/product pair of a
//!   reaction (reaction id, name and direction as edge attributes).
//!
//! Relations (KGML `PPrel`, GPML lines, ...) are exported as edges of type `relation`.

use crate::model::*;

/// Shape of the exported graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GraphKind {
    #[default]
    Bipartite,
    Species,
}

/// Options for GraphML / GML export.
#[derive(Debug, Clone)]
pub struct GraphOptions {
    pub kind: GraphKind,
    /// Entities left out together with their edges (e.g. currency metabolites `atp_c`, `h2o_c`).
    pub ignore: Vec<String>,
    /// Export `Pathway::relations` as edges (default `true`).
    pub relations: bool,
}

impl Default for GraphOptions {
    fn default() -> Self {
        GraphOptions { kind: GraphKind::Bipartite, ignore: Vec::new(), relations: true }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Attr {
    Str(String),
    Real(f64),
    Int(i64),
    Bool(bool),
}

pub(crate) type Attrs = Vec<(&'static str, Attr)>;

pub(crate) struct ExNode {
    pub id: String,
    pub attrs: Attrs,
}

pub(crate) struct ExEdge {
    pub source: usize,
    pub target: usize,
    pub attrs: Attrs,
}

pub(crate) struct ExGraph {
    pub attrs: Attrs,
    pub nodes: Vec<ExNode>,
    pub edges: Vec<ExEdge>,
}

fn kind_name(k: EntityKind) -> &'static str {
    match k {
        EntityKind::Compound => "compound",
        EntityKind::Gene => "gene",
        EntityKind::Rna => "rna",
        EntityKind::Protein => "protein",
        EntityKind::Enzyme => "enzyme",
        EntityKind::Complex => "complex",
        EntityKind::Group => "group",
        EntityKind::Map => "map",
        EntityKind::Other => "other",
    }
}

fn format_name(f: Format) -> &'static str {
    match f {
        Format::Kgml => "KGML",
        Format::Sbml => "SBML",
        Format::BioPax => "BioPAX",
        Format::CobraJson => "COBRA JSON",
        Format::Gpml => "GPML",
        Format::Metatool => "Metatool",
        Format::Mat => "MAT",
        Format::GraphMl => "GraphML",
        Format::Gml => "GML",
        Format::Unknown => "unknown",
    }
}

fn xrefs_text(x: &[Xref]) -> Option<String> {
    (!x.is_empty()).then(|| x.iter().map(|x| format!("{}:{}", x.db, x.id)).collect::<Vec<_>>().join(";"))
}

fn push_str(a: &mut Attrs, k: &'static str, v: &Option<String>) {
    if let Some(v) = v.as_ref().filter(|v| !v.is_empty()) {
        a.push((k, Attr::Str(v.clone())));
    }
}

fn push_real(a: &mut Attrs, k: &'static str, v: Option<f64>) {
    if let Some(v) = v.filter(|v| v.is_finite()) {
        a.push((k, Attr::Real(v)));
    }
}

pub(crate) fn build(p: &Pathway, o: &GraphOptions) -> ExGraph {
    let skip: std::collections::HashSet<&str> = o.ignore.iter().map(String::as_str).collect();
    let m = &p.meta;

    let mut attrs: Attrs = vec![("id", Attr::Str(p.id.clone())), ("name", Attr::Str(p.name.clone()))];
    push_str(&mut attrs, "title", &p.title);
    push_str(&mut attrs, "organism", &p.organism);
    attrs.push(("source", Attr::Str(format_name(p.source).into())));
    attrs.push(("graphType", Attr::Str(if o.kind == GraphKind::Bipartite { "bipartite" } else { "species" }.into())));
    push_str(&mut attrs, "description", &m.description);
    push_str(&mut attrs, "version", &m.version);
    push_str(&mut attrs, "created", &m.created);
    push_str(&mut attrs, "lastModified", &m.last_modified);
    push_str(&mut attrs, "license", &m.license);
    push_str(&mut attrs, "dataSource", &m.data_source);
    push_str(&mut attrs, "link", &m.link);
    if !m.authors.is_empty() {
        attrs.push(("authors", Attr::Str(m.authors.join("; "))));
    }

    let mut g = ExGraph { attrs, nodes: Vec::new(), edges: Vec::new() };
    let mut index: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();

    for e in p.entities.iter().filter(|e| !skip.contains(e.id.as_str())) {
        let mut a: Attrs = vec![("name", Attr::Str(e.label().to_string())), ("type", Attr::Str(kind_name(e.kind).into()))];
        push_str(&mut a, "compartment", &e.compartment);
        if !e.synonyms.is_empty() {
            a.push(("synonyms", Attr::Str(e.synonyms.join(";"))));
        }
        push_str(&mut a, "formula", &e.formula);
        if let Some(c) = e.charge {
            a.push(("charge", Attr::Int(c as i64)));
        }
        push_real(&mut a, "mass", e.mass);
        push_real(&mut a, "initialAmount", e.initial_amount);
        if e.boundary {
            a.push(("boundary", Attr::Bool(true)));
        }
        if let Some(x) = xrefs_text(&e.xrefs) {
            a.push(("xrefs", Attr::Str(x)));
        }
        if let Some(gr) = &e.graphics {
            a.push(("x", Attr::Real(gr.x)));
            a.push(("y", Attr::Real(gr.y)));
            a.push(("width", Attr::Real(gr.width)));
            a.push(("height", Attr::Real(gr.height)));
            push_str(&mut a, "shape", &gr.shape);
            push_str(&mut a, "fgColor", &gr.fg_color);
            push_str(&mut a, "bgColor", &gr.bg_color);
        }
        index.insert(&e.id, g.nodes.len());
        g.nodes.push(ExNode { id: e.id.clone(), attrs: a });
    }

    if o.kind == GraphKind::Bipartite {
        for r in &p.reactions {
            let mut a: Attrs = vec![("name", Attr::Str(r.label().to_string())), ("type", Attr::Str("reaction".into())), ("reversible", Attr::Bool(r.reversible))];
            push_real(&mut a, "lowerBound", r.lower_bound);
            push_real(&mut a, "upperBound", r.upper_bound);
            if r.objective != 0.0 {
                push_real(&mut a, "objective", Some(r.objective));
            }
            push_str(&mut a, "geneRule", &r.gene_rule);
            push_str(&mut a, "subsystem", &r.extra.get("subsystem").cloned());
            if let Some(x) = xrefs_text(&r.xrefs) {
                a.push(("xrefs", Attr::Str(x)));
            }
            let rn = g.nodes.len();
            g.nodes.push(ExNode { id: r.id.clone(), attrs: a });
            for s in &r.reactants {
                if let Some(&i) = index.get(s.entity.as_str()) {
                    g.edges.push(ExEdge { source: i, target: rn, attrs: vec![("type", Attr::Str("substrate".into())), ("stoichiometry", Attr::Real(s.stoichiometry)), ("reaction", Attr::Str(r.id.clone()))] });
                }
            }
            for s in &r.products {
                if let Some(&i) = index.get(s.entity.as_str()) {
                    g.edges.push(ExEdge { source: rn, target: i, attrs: vec![("type", Attr::Str("product".into())), ("stoichiometry", Attr::Real(s.stoichiometry)), ("reaction", Attr::Str(r.id.clone()))] });
                }
            }
            for md in &r.modifiers {
                if let Some(&i) = index.get(md.as_str()) {
                    g.edges.push(ExEdge { source: i, target: rn, attrs: vec![("type", Attr::Str("modifier".into())), ("reaction", Attr::Str(r.id.clone()))] });
                }
            }
        }
    } else {
        for r in &p.reactions {
            for s in &r.reactants {
                for t in &r.products {
                    if let (Some(&a), Some(&b)) = (index.get(s.entity.as_str()), index.get(t.entity.as_str())) {
                        if a != b {
                            g.edges.push(ExEdge {
                                source: a,
                                target: b,
                                attrs: vec![
                                    ("type", Attr::Str("reaction".into())),
                                    ("reaction", Attr::Str(r.id.clone())),
                                    ("name", Attr::Str(r.label().to_string())),
                                    ("reversible", Attr::Bool(r.reversible)),
                                ],
                            });
                        }
                    }
                }
            }
        }
    }

    if o.relations {
        for rel in &p.relations {
            if let (Some(&a), Some(&b)) = (index.get(rel.from.as_str()), index.get(rel.to.as_str())) {
                let mut at: Attrs = vec![("type", Attr::Str("relation".into()))];
                if !rel.kind.is_empty() {
                    at.push(("kind", Attr::Str(rel.kind.clone())));
                }
                if !rel.subtypes.is_empty() {
                    at.push(("subtypes", Attr::Str(rel.subtypes.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(";"))));
                }
                g.edges.push(ExEdge { source: a, target: b, attrs: at });
            }
        }
    }
    g
}
