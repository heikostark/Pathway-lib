//! GPML (GenMAPP / PathVisio / WikiPathways) reader and writer.
//!
//! Reading accepts the GPML versions 2007–2013a (the namespace is not checked; attribute names
//! are matched case-insensitively; coordinates of the pre-2010 versions are divided by 15).
//! Writing produces GPML 2013a (`Interaction` elements, pixel coordinates).
//!
//! GPML describes a drawing, so the mapping to the reaction model is interpretive:
//! * `DataNode` → [`Entity`] (`Metabolite` → compound, `GeneProduct` → gene, `Protein`, `Rna`,
//!   `Complex`, `Pathway` → map); `Group` → entity with `components`
//! * a line between two metabolites → [`Reaction`] (reversible when both ends have an arrow);
//!   lines that end/start on an *anchor* of such a line add substrates/products, and
//!   catalysis/stimulation/inhibition arrows from other nodes become modifiers
//! * every other line between two nodes → [`Relation`] (`kind` = arrow head, e.g. `mim-catalysis`)
//! * labels are kept as `Map` entities when a line refers to them
//!
//! Not represented: stoichiometry (GPML has none, coefficients are written as 1), gene rules,
//! shapes, states, info boxes and the embedded BioPAX literature section.

use crate::error::{Result, format_err};
use crate::model::*;
use crate::xml::{Element, local};
use std::collections::{HashMap, HashSet};
use std::path::Path;

const FMT: &str = "GPML";
/// `Comment/@Source` that WikiPathways uses for the pathway description.
const DESCRIPTION_SOURCE: &str = "WikiPathways-description";
const NS_WRITE: &str = "http://pathvisio.org/GPML/2013a";

/// `(GPML database name, identifier prefix used in the common model)`
const DB_TABLE: &[(&str, &str)] = &[
    ("Entrez Gene", "ncbigene"),
    ("ChEBI", "chebi"),
    ("KEGG Compound", "kegg.compound"),
    ("KEGG Glycan", "kegg.glycan"),
    ("KEGG Reaction", "kegg.reaction"),
    ("PubChem-compound", "pubchem.compound"),
    ("PubChem-substance", "pubchem.substance"),
    ("HMDB", "hmdb"),
    ("Ensembl", "ensembl"),
    ("Uniprot-TrEMBL", "uniprot"),
    ("UniProt", "uniprot"),
    ("Wikipedia", "wikipedia"),
    ("CAS", "cas"),
    ("Enzyme Nomenclature", "ec-code"),
    ("Reactome", "reactome"),
    ("WikiPathways", "wikipathways"),
];

fn db_from_gpml(db: &str) -> String {
    DB_TABLE
        .iter()
        .find(|(g, _)| g.eq_ignore_ascii_case(db))
        .map(|(_, c)| c.to_string())
        .unwrap_or_else(|| db.to_string())
}

fn db_to_gpml(db: &str) -> String {
    DB_TABLE.iter().find(|(_, c)| *c == db).map(|(g, _)| g.to_string()).unwrap_or_else(|| db.to_string())
}

fn attr<'a>(e: &'a Element, key: &str) -> Option<&'a str> {
    e.attrs.iter().find(|(k, _)| local(k).eq_ignore_ascii_case(key)).map(|(_, v)| v.as_str())
}

fn num(e: &Element, key: &str) -> Option<f64> {
    attr(e, key).and_then(|v| v.trim().parse().ok())
}

fn kind_from_type(t: &str) -> EntityKind {
    match t {
        "Metabolite" => EntityKind::Compound,
        "GeneProduct" => EntityKind::Gene,
        "Protein" => EntityKind::Protein,
        "Rna" => EntityKind::Rna,
        "Complex" => EntityKind::Complex,
        "Pathway" => EntityKind::Map,
        _ => EntityKind::Other,
    }
}

fn type_from_kind(e: &Entity) -> String {
    if let Some(t) = e.extra.get("gpml_type") {
        return t.clone();
    }
    match e.kind {
        EntityKind::Compound => "Metabolite",
        EntityKind::Gene => "GeneProduct",
        EntityKind::Protein | EntityKind::Enzyme => "Protein",
        EntityKind::Rna => "Rna",
        EntityKind::Complex | EntityKind::Group => "Complex",
        EntityKind::Map => "Pathway",
        EntityKind::Other => "Unknown",
    }
    .to_string()
}

const CONTROL_HEADS: &[&str] =
    &["mim-catalysis", "mim-stimulation", "mim-inhibition", "mim-necessary-stimulation", "TBar", "Arrow"];

struct Point {
    graph_ref: Option<String>,
    arrow: Option<String>,
}

struct Line {
    id: String,
    style: Option<String>,
    name: Option<String>,
    points: Vec<Point>,
    anchors: Vec<String>,
}

enum End {
    Entity(String),
    Anchor(String),
    Free,
}

/// Parse a GPML document from a string.
pub fn read_str(xml: &str) -> Result<Pathway> {
    let root = Element::parse(xml)?;
    if root.local_name() != "Pathway" {
        return Err(format_err(FMT, format!("root element is <{}>, expected <Pathway>", root.name)));
    }
    let ns = root.attrs.iter().find(|(k, _)| k == "xmlns").map(|(_, v)| v.as_str()).unwrap_or("");
    let scale = if ns.contains("2008a") || ns.contains("2007") { 1.0 / 15.0 } else { 1.0 };

    let name = attr(&root, "Name").unwrap_or("pathway").to_string();
    let mut p = Pathway {
        id: name.clone(),
        name,
        organism: attr(&root, "Organism").map(str::to_string),
        source: Format::Gpml,
        ..Default::default()
    };
    let m = &mut p.meta;
    m.license = attr(&root, "License").map(str::to_string);
    m.last_modified = attr(&root, "Last-Modified").map(str::to_string);
    m.version = attr(&root, "Version").map(str::to_string);
    m.data_source = attr(&root, "Data-Source").map(str::to_string);
    m.maintainer = attr(&root, "Maintainer").map(str::to_string);
    m.email = attr(&root, "Email").map(str::to_string);
    if let Some(a) = attr(&root, "Author") {
        m.authors = a.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect();
    }
    for c in root.children_named("Comment") {
        let src = attr(c, "Source").unwrap_or("").to_string();
        let text = c.text();
        if src == DESCRIPTION_SOURCE && m.description.is_none() {
            m.description = Some(text);
        } else {
            m.comments.push(Comment { source: src, text });
        }
    }

    let mut used: HashSet<String> = HashSet::new();
    let mut counter = 0usize;
    let mut fresh = |prefix: &str, wanted: Option<&str>, used: &mut HashSet<String>| -> String {
        if let Some(w) = wanted.filter(|w| !w.is_empty() && !used.contains(*w)) {
            used.insert(w.to_string());
            return w.to_string();
        }
        loop {
            counter += 1;
            let id = format!("{prefix}{counter}");
            if used.insert(id.clone()) {
                return id;
            }
        }
    };

    // groups first, so that GroupRef can be resolved
    let mut group_ids: HashMap<String, String> = HashMap::new(); // GroupId -> entity id
    for g in root.children_named("Group") {
        let gid = attr(g, "GroupId").unwrap_or("");
        let id = fresh("group", attr(g, "GraphId").or(Some(gid)), &mut used);
        group_ids.insert(gid.to_string(), id.clone());
        let style = attr(g, "Style").unwrap_or("Group");
        let mut e = Entity::new(&id, id.clone(), if style == "Complex" { EntityKind::Complex } else { EntityKind::Group });
        e.name = attr(g, "TextLabel").unwrap_or(&id).to_string();
        p.entities.push(e);
    }

    for dn in root.children_named("DataNode") {
        let id = fresh("node", attr(dn, "GraphId"), &mut used);
        let ty = attr(dn, "Type").unwrap_or("Unknown");
        let mut e = Entity::new(&id, attr(dn, "TextLabel").unwrap_or(&id), kind_from_type(ty));
        if e.kind == EntityKind::Other && ty != "Unknown" {
            e.extra.insert("gpml_type".into(), ty.to_string());
        }
        if let Some(x) = dn.child("Xref") {
            let (db, xid) = (attr(x, "Database").unwrap_or(""), attr(x, "ID").unwrap_or(""));
            if !db.is_empty() && !xid.is_empty() {
                e.xrefs.push(Xref::new(db_from_gpml(db), xid));
            }
        }
        if let Some(g) = dn.child("Graphics") {
            e.graphics = Some(Graphics {
                label: attr(dn, "TextLabel").map(str::to_string),
                x: num(g, "CenterX").unwrap_or(0.0) * scale,
                y: num(g, "CenterY").unwrap_or(0.0) * scale,
                width: num(g, "Width").unwrap_or(0.0) * scale,
                height: num(g, "Height").unwrap_or(0.0) * scale,
                shape: attr(g, "ShapeType").map(str::to_string),
                fg_color: attr(g, "Color").map(|c| format!("#{}", c.trim_start_matches('#'))),
                bg_color: attr(g, "FillColor").map(|c| format!("#{}", c.trim_start_matches('#'))),
            });
        }
        if let Some(gr) = attr(dn, "GroupRef") {
            if let Some(gid) = group_ids.get(gr) {
                if let Some(ge) = p.entity_mut(gid) {
                    ge.components.push(id.clone());
                }
            }
        }
        p.entities.push(e);
    }

    let mut labels: HashMap<String, (String, Option<Graphics>)> = HashMap::new();
    for l in root.children_named("Label") {
        if let Some(gid) = attr(l, "GraphId") {
            let g = l.child("Graphics").map(|g| Graphics {
                label: attr(l, "TextLabel").map(str::to_string),
                x: num(g, "CenterX").unwrap_or(0.0) * scale,
                y: num(g, "CenterY").unwrap_or(0.0) * scale,
                width: num(g, "Width").unwrap_or(0.0) * scale,
                height: num(g, "Height").unwrap_or(0.0) * scale,
                ..Default::default()
            });
            labels.insert(gid.to_string(), (attr(l, "TextLabel").unwrap_or(gid).to_string(), g));
        }
    }

    // lines
    let mut lines: Vec<Line> = Vec::new();
    for l in root.elements().filter(|e| matches!(e.local_name(), "Line" | "GraphicalLine" | "Interaction")) {
        let id = fresh("line", attr(l, "GraphId"), &mut used);
        let g = l.child("Graphics");
        let points = g
            .map(|g| {
                g.children_named("Point")
                    .map(|pt| Point {
                        graph_ref: attr(pt, "GraphRef").map(str::to_string),
                        arrow: attr(pt, "ArrowHead").filter(|a| !a.is_empty() && *a != "Line").map(str::to_string),
                    })
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let anchors = g
            .map(|g| {
                g.children_named("Anchor")
                    .map(|a| attr(a, "GraphId").map(str::to_string).unwrap_or_default())
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let name = l
            .children_named("Comment")
            .find(|c| attr(c, "Source") == Some("pathwaykit-reaction"))
            .map(|c| c.text());
        let style = attr(l, "Style").or_else(|| g.and_then(|g| attr(g, "LineStyle"))).map(str::to_string);
        lines.push(Line { id, style, name, points, anchors });
    }
    let anchor_ids: HashSet<&str> = lines.iter().flat_map(|l| l.anchors.iter().map(String::as_str)).collect();

    let ensure_label = |gref: &str, p: &mut Pathway| -> bool {
        if p.entity(gref).is_some() {
            return true;
        }
        if let Some((text, g)) = labels.get(gref) {
            let mut e = Entity::new(gref, text.clone(), EntityKind::Map);
            e.graphics = g.clone();
            p.entities.push(e);
            true
        } else {
            false
        }
    };
    let resolve = |pt: Option<&Point>, p: &mut Pathway| -> End {
        let Some(r) = pt.and_then(|pt| pt.graph_ref.as_deref()) else { return End::Free };
        if anchor_ids.contains(r) {
            End::Anchor(r.to_string())
        } else if group_ids.contains_key(r) {
            End::Entity(group_ids[r].clone())
        } else if ensure_label(r, p) {
            End::Entity(r.to_string())
        } else {
            End::Free
        }
    };

    let is_compound = |p: &Pathway, id: &str| p.entity(id).is_some_and(|e| e.kind == EntityKind::Compound);

    // pass 1: reaction lines (metabolite → metabolite)
    let mut host: HashMap<String, usize> = HashMap::new(); // anchor id -> reaction index
    let mut consumed: HashSet<usize> = HashSet::new();
    for (i, l) in lines.iter().enumerate() {
        let (a, b) = (resolve(l.points.first(), &mut p), resolve(l.points.last(), &mut p));
        if let (End::Entity(s), End::Entity(t)) = (a, b) {
            if is_compound(&p, &s) && is_compound(&p, &t) {
                let head_start = l.points.first().and_then(|pt| pt.arrow.as_ref()).is_some();
                let head_end = l.points.last().and_then(|pt| pt.arrow.as_ref()).is_some();
                let (from, to) = if head_start && !head_end { (t, s) } else { (s, t) };
                let mut r = Reaction::new(&l.id, head_start && head_end);
                if let Some(n) = &l.name {
                    r.name = n.clone();
                }
                r.reactants.push(StoichRef::new(from, 1.0));
                r.products.push(StoichRef::new(to, 1.0));
                r.extra.insert("gpml_line".into(), l.id.clone());
                if let Some(st) = &l.style {
                    r.extra.insert("gpml_style".into(), st.clone());
                }
                p.reactions.push(r);
                for an in &l.anchors {
                    host.insert(an.clone(), p.reactions.len() - 1);
                }
                consumed.insert(i);
            }
        }
    }

    // pass 2: everything else
    for (i, l) in lines.iter().enumerate() {
        if consumed.contains(&i) {
            continue;
        }
        let (a, b) = (resolve(l.points.first(), &mut p), resolve(l.points.last(), &mut p));
        let end_arrow = l.points.last().and_then(|pt| pt.arrow.clone());
        match (a, b) {
            (End::Entity(s), End::Anchor(an)) => {
                let Some(&ri) = host.get(&an) else { continue };
                let control = end_arrow.as_deref().is_some_and(|h| CONTROL_HEADS.contains(&h));
                if is_compound(&p, &s) && !control {
                    p.reactions[ri].reactants.push(StoichRef::new(s, 1.0));
                } else {
                    let r = &mut p.reactions[ri];
                    if !r.modifiers.contains(&s) {
                        r.modifiers.push(s.clone());
                    }
                    if let Some(h) = end_arrow {
                        r.extra.insert(format!("modifier:{s}"), h);
                    }
                }
            }
            (End::Anchor(an), End::Entity(t)) => {
                let Some(&ri) = host.get(&an) else { continue };
                if is_compound(&p, &t) {
                    p.reactions[ri].products.push(StoichRef::new(t, 1.0));
                }
            }
            (End::Entity(s), End::Entity(t)) => {
                let mut subtypes = Vec::new();
                if let Some(h) = &end_arrow {
                    subtypes.push(("ArrowHead".to_string(), h.clone()));
                }
                if let Some(st) = &l.style {
                    subtypes.push(("Style".to_string(), st.clone()));
                }
                p.relations.push(Relation {
                    from: s,
                    to: t,
                    kind: end_arrow.unwrap_or_else(|| "line".into()),
                    subtypes,
                });
            }
            _ => {}
        }
    }
    Ok(p)
}

pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    read_str(&std::fs::read_to_string(path)?)
}

// ───────────────────────── writing ─────────────────────────

fn ncname(raw: &str) -> String {
    let mut s: String = raw
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.') { c } else { '_' })
        .collect();
    if !s.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '_') {
        s.insert(0, '_');
    }
    s
}

fn arrow_for(kind: &str, subtypes: &[(String, String)]) -> Option<String> {
    const KNOWN: &[&str] = &[
        "Arrow", "TBar", "mim-catalysis", "mim-inhibition", "mim-stimulation", "mim-binding", "mim-conversion",
        "mim-necessary-stimulation", "mim-modification", "mim-cleavage", "mim-transcription-translation",
        "mim-covalent-bond", "mim-translocation",
    ];
    if kind == "line" {
        return None;
    }
    if KNOWN.contains(&kind) {
        return Some(kind.to_string());
    }
    if let Some((_, v)) = subtypes.iter().find(|(n, _)| n == "ArrowHead") {
        return Some(v.clone());
    }
    if subtypes.iter().any(|(n, _)| n.contains("inhibition")) {
        return Some("TBar".into());
    }
    Some("Arrow".into())
}

fn color(c: &Option<String>) -> String {
    c.as_deref().map(|c| c.trim_start_matches('#').to_string()).unwrap_or_else(|| "000000".into())
}

/// Serialise to GPML 2013a.
pub fn write_string(p: &Pathway) -> Result<String> {
    let mut used: HashSet<String> = HashSet::new();
    let mut ids: HashMap<String, String> = HashMap::new();
    let unique = |raw: &str, used: &mut HashSet<String>| -> String {
        let base = ncname(raw);
        let mut id = base.clone();
        let mut n = 2;
        while used.contains(&id) {
            id = format!("{base}_{n}");
            n += 1;
        }
        used.insert(id.clone());
        id
    };
    for e in &p.entities {
        let id = unique(&e.id, &mut used);
        ids.insert(e.id.clone(), id);
    }

    let mut root = Element::new("Pathway")
        .with_attr("xmlns", NS_WRITE)
        .with_attr("Name", if p.name.is_empty() { p.id.clone() } else { p.name.clone() });
    if let Some(o) = &p.organism {
        root.set_attr("Organism", o.clone());
    }
    let m = &p.meta;
    for (key, v) in [
        ("Data-Source", &m.data_source),
        ("Version", &m.version),
        ("Maintainer", &m.maintainer),
        ("Email", &m.email),
        ("Last-Modified", &m.last_modified),
        ("License", &m.license),
    ] {
        if let Some(v) = v {
            root.set_attr(key, v.clone());
        }
    }
    if !m.authors.is_empty() {
        root.set_attr("Author", m.authors.join(", "));
    }
    if let Some(d) = &m.description {
        root.push(Element::new("Comment").with_attr("Source", DESCRIPTION_SOURCE).with_text(d.clone()));
    }
    for c in &m.comments {
        let mut el = Element::new("Comment").with_text(c.text.clone());
        if !c.source.is_empty() {
            el.set_attr("Source", c.source.clone());
        }
        root.push(el);
    }

    // layout: use stored graphics or a simple grid
    let mut centre: HashMap<&str, (f64, f64)> = HashMap::new();
    let mut nodes: Vec<Element> = Vec::new();
    let mut groups: Vec<Element> = Vec::new();
    let group_of: HashMap<&str, &str> = p
        .entities
        .iter()
        .filter(|e| matches!(e.kind, EntityKind::Group | EntityKind::Complex) && !e.components.is_empty())
        .flat_map(|g| g.components.iter().map(move |c| (c.as_str(), g.id.as_str())))
        .collect();
    let mut max_x = 0.0f64;
    let mut max_y = 0.0f64;
    for (i, e) in p.entities.iter().enumerate() {
        let (w, h) = e.graphics.as_ref().map(|g| (g.width, g.height)).filter(|(w, h)| *w > 0.0 && *h > 0.0).unwrap_or((90.0, 20.0));
        let (x, y) = match &e.graphics {
            Some(g) if g.x != 0.0 || g.y != 0.0 => (g.x, g.y),
            _ => (80.0 + (i % 10) as f64 * 130.0, 100.0 + (i / 10) as f64 * 70.0),
        };
        centre.insert(&e.id, (x, y));
        max_x = max_x.max(x + w);
        max_y = max_y.max(y + h);
        let gid = &ids[&e.id];
        if matches!(e.kind, EntityKind::Group | EntityKind::Complex) && !e.components.is_empty() {
            groups.push(
                Element::new("Group")
                    .with_attr("GroupId", gid.clone())
                    .with_attr("GraphId", gid.clone())
                    .with_attr("Style", if e.kind == EntityKind::Complex { "Complex" } else { "Group" }),
            );
            continue;
        }
        let mut n = Element::new("DataNode")
            .with_attr("TextLabel", e.label().to_string())
            .with_attr("GraphId", gid.clone())
            .with_attr("Type", type_from_kind(e));
        if let Some(g) = group_of.get(e.id.as_str()) {
            n.set_attr("GroupRef", ids[*g].clone());
        }
        n.push(
            Element::new("Graphics")
                .with_attr("Color", color(&e.graphics.as_ref().and_then(|g| g.fg_color.clone())))
                .with_attr("CenterX", x.to_string())
                .with_attr("CenterY", y.to_string())
                .with_attr("Width", w.to_string())
                .with_attr("Height", h.to_string())
                .with_attr("ZOrder", "32768"),
        );
        let (db, xid) = e
            .xrefs
            .first()
            .map(|x| (db_to_gpml(&x.db), x.id.clone()))
            .unwrap_or_default();
        n.push(Element::new("Xref").with_attr("Database", db).with_attr("ID", xid));
        nodes.push(n);
    }

    let pos = |id: &str| centre.get(id).copied().unwrap_or((0.0, 0.0));
    let point = |entity: &str, head: Option<&str>, ids: &HashMap<String, String>| {
        let (x, y) = pos(entity);
        let mut e = Element::new("Point")
            .with_attr("X", x.to_string())
            .with_attr("Y", y.to_string())
            .with_attr("GraphRef", ids.get(entity).cloned().unwrap_or_default())
            .with_attr("RelX", "0.0")
            .with_attr("RelY", "0.0");
        if let Some(h) = head {
            e.set_attr("ArrowHead", h);
        }
        e
    };
    let anchor_point = |anchor: &str, x: f64, y: f64, head: Option<&str>| {
        let mut e = Element::new("Point")
            .with_attr("X", x.to_string())
            .with_attr("Y", y.to_string())
            .with_attr("GraphRef", anchor)
            .with_attr("RelX", "0.0")
            .with_attr("RelY", "0.0");
        if let Some(h) = head {
            e.set_attr("ArrowHead", h);
        }
        e
    };
    let line = |id: Option<&str>, points: Vec<Element>, anchor: Option<&str>, comment: Option<&str>, style: Option<&str>| {
        let mut l = Element::new("Interaction");
        if let Some(id) = id {
            l.set_attr("GraphId", id);
        }
        if let Some(c) = comment {
            l.push(Element::new("Comment").with_attr("Source", "pathwaykit-reaction").with_text(c));
        }
        let mut g = Element::new("Graphics")
            .with_attr("ZOrder", "12288")
            .with_attr("Color", "000000")
            .with_attr("LineStyle", style.unwrap_or("Solid"));
        for pt in points {
            g.push(pt);
        }
        if let Some(a) = anchor {
            g.push(Element::new("Anchor").with_attr("Position", "0.5").with_attr("Shape", "None").with_attr("GraphId", a));
        }
        l.push(g);
        // Interaction requires an Xref child (empty: no database reference)
        l.push(Element::new("Xref").with_attr("Database", "").with_attr("ID", ""));
        l
    };

    let mut lines: Vec<Element> = Vec::new();
    for r in &p.reactions {
        let (Some(s), Some(t)) = (r.reactants.first(), r.products.first()) else { continue };
        if p.entity(&s.entity).is_none() || p.entity(&t.entity).is_none() {
            continue;
        }
        let lid = unique(&format!("rxn_{}", r.id), &mut used);
        let aid = unique(&format!("anchor_{}", r.id), &mut used);
        let (sx, sy) = pos(&s.entity);
        let (tx, ty) = pos(&t.entity);
        let (mx, my) = ((sx + tx) / 2.0, (sy + ty) / 2.0);
        let comment = (r.label() != r.id).then_some(r.label());
        lines.push(line(
            Some(&lid),
            vec![
                point(&s.entity, r.reversible.then_some("Arrow"), &ids),
                point(&t.entity, Some("Arrow"), &ids),
            ],
            Some(&aid),
            comment,
            None,
        ));
        for extra in r.reactants.iter().skip(1).filter(|x| p.entity(&x.entity).is_some()) {
            lines.push(line(None, vec![point(&extra.entity, None, &ids), anchor_point(&aid, mx, my, None)], None, None, None));
        }
        for extra in r.products.iter().skip(1).filter(|x| p.entity(&x.entity).is_some()) {
            lines.push(line(None, vec![anchor_point(&aid, mx, my, None), point(&extra.entity, Some("Arrow"), &ids)], None, None, None));
        }
        for m in r.modifiers.iter().filter(|m| p.entity(m).is_some()) {
            let head = r.extra.get(&format!("modifier:{m}")).map(String::as_str).unwrap_or("mim-catalysis");
            lines.push(line(None, vec![point(m, None, &ids), anchor_point(&aid, mx, my, Some(head))], None, None, None));
        }
    }
    for rel in &p.relations {
        if p.entity(&rel.from).is_none() || p.entity(&rel.to).is_none() {
            continue;
        }
        let head = arrow_for(&rel.kind, &rel.subtypes);
        let style = rel.subtypes.iter().find(|(n, _)| n == "Style").map(|(_, v)| v.as_str());
        lines.push(line(None, vec![point(&rel.from, None, &ids), point(&rel.to, head.as_deref(), &ids)], None, None, style));
    }

    root.push(Element::new("Graphics").with_attr("BoardWidth", (max_x + 100.0).to_string()).with_attr("BoardHeight", (max_y + 100.0).to_string()));
    for n in nodes {
        root.push(n);
    }
    for l in lines {
        root.push(l);
    }
    for g in groups {
        root.push(g);
    }
    root.push(Element::new("InfoBox").with_attr("CenterX", "0.0").with_attr("CenterY", "0.0"));
    root.to_document()
}

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}
