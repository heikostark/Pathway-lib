//! BioPAX Level 3 (RDF/XML) reader and writer.
//!
//! Supported classes: `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity`
//! (→ [`Entity`]), `Conversion` and subclasses (→ [`Reaction`]), `Catalysis`/`Control`
//! (→ reaction modifiers), `Pathway`, `*Reference` (formula, weight, sequence, xrefs),
//! `CellularLocationVocabulary` (→ compartments), `BioSource` and the `Xref` classes.
//! RDF is processed as XML, so the usual RDF/XML striping with `rdf:resource` links and
//! inline nested objects is handled, but other RDF serialisations (Turtle, N-Triples) are not.

use crate::error::{Result, format_err};
use crate::model::*;
use crate::xml::{Element, local};
use std::collections::{HashMap, HashSet};
use std::path::Path;

const FMT: &str = "BioPAX";
const NS_BP: &str = "http://www.biopax.org/release/biopax-level3.owl#";
const NS_RDF: &str = "http://www.w3.org/1999/02/22-rdf-syntax-ns#";
const NS_RDFS: &str = "http://www.w3.org/2000/01/rdf-schema#";
const NS_OWL: &str = "http://www.w3.org/2002/07/owl#";
const NS_XSD: &str = "http://www.w3.org/2001/XMLSchema#";

const PHYSICAL: &[&str] = &[
    "SmallMolecule", "Protein", "Dna", "Rna", "DnaRegion", "RnaRegion", "Complex", "PhysicalEntity",
];
const CONVERSIONS: &[&str] = &[
    "Conversion",
    "BiochemicalReaction",
    "TransportWithBiochemicalReaction",
    "Transport",
    "ComplexAssembly",
    "Degradation",
];
const CONTROLS: &[&str] = &["Catalysis", "Control", "Modulation", "TemplateReactionRegulation"];

fn kind_of(class: &str) -> EntityKind {
    match class {
        "SmallMolecule" => EntityKind::Compound,
        "Protein" => EntityKind::Protein,
        "Dna" | "DnaRegion" => EntityKind::Gene,
        "Rna" | "RnaRegion" => EntityKind::Rna,
        "Complex" => EntityKind::Complex,
        _ => EntityKind::Other,
    }
}

fn class_of(kind: EntityKind) -> &'static str {
    match kind {
        EntityKind::Compound => "SmallMolecule",
        EntityKind::Protein | EntityKind::Enzyme => "Protein",
        EntityKind::Gene => "Dna",
        EntityKind::Rna => "Rna",
        EntityKind::Complex | EntityKind::Group => "Complex",
        EntityKind::Map | EntityKind::Other => "PhysicalEntity",
    }
}

fn reference_class(kind: EntityKind) -> Option<&'static str> {
    match kind {
        EntityKind::Compound => Some("SmallMoleculeReference"),
        EntityKind::Protein | EntityKind::Enzyme => Some("ProteinReference"),
        EntityKind::Gene => Some("DnaReference"),
        EntityKind::Rna => Some("RnaReference"),
        _ => None,
    }
}

// ───────────────────────── reading ─────────────────────────

struct Ctx<'a> {
    index: HashMap<String, &'a Element>,
    /// `xml:base` of the document (used to match `#id` and absolute URIs)
    base: String,
}

impl<'a> Ctx<'a> {
    fn key_of(e: &Element) -> Option<String> {
        e.attr("ID").or(e.attr("about")).map(|s| s.trim_start_matches('#').to_string())
    }

    /// Find the index key for a reference: exact, `#id`, or an absolute URI starting with the base.
    fn lookup_key(&self, r: &str) -> Option<String> {
        let plain = r.trim_start_matches('#');
        let candidates = [
            r.to_string(),
            plain.to_string(),
            r.strip_prefix(self.base.as_str()).unwrap_or(r).trim_start_matches('#').to_string(),
        ];
        candidates.into_iter().find(|c| self.index.contains_key(c))
    }

    /// Follow `rdf:resource` or take the nested element of a property.
    fn target(&self, prop: &'a Element) -> Option<(String, &'a Element)> {
        if let Some(r) = prop.attr("resource") {
            let key = self.lookup_key(r)?;
            return self.index.get(&key).map(|e| (key, *e));
        }
        let el = prop.elements().next()?;
        let id = Self::key_of(el).unwrap_or_else(|| format!("_anon_{}", el.name));
        Some((id, el))
    }

    fn targets(&self, e: &'a Element, prop: &str) -> Vec<(String, &'a Element)> {
        e.children_named(prop).filter_map(|c| self.target(c)).collect()
    }

    fn display_name(&self, e: &Element, fallback: &str) -> String {
        e.child("displayName")
            .map(|c| c.text())
            .or_else(|| e.child("standardName").map(|c| c.text()))
            .or_else(|| e.child("name").map(|c| c.text()))
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| fallback.to_string())
    }

    fn xrefs(&self, e: &'a Element) -> Vec<Xref> {
        self.targets(e, "xref")
            .into_iter()
            .filter(|(_, x)| local(&x.name).ends_with("Xref"))
            .filter_map(|(_, x)| {
                let db = x.child("db")?.text();
                let id = x.child("id")?.text();
                if db.is_empty() || id.is_empty() {
                    return None;
                }
                Some(Xref::new(db.to_lowercase(), id))
            })
            .collect()
    }
}

fn ensure_entity(ctx: &Ctx<'_>, p: &mut Pathway, id: &str, el: &Element) {
    if p.entity(id).is_some() {
        return;
    }
    let class = el.local_name();
    let mut e = Entity::new(id, ctx.display_name(el, id), kind_of(class));
    e.xrefs = ctx.xrefs(el);
    if let Some((_, r)) = ctx.targets(el, "entityReference").into_iter().next() {
        for x in ctx.xrefs(r) {
            if !e.xrefs.contains(&x) {
                e.xrefs.push(x);
            }
        }
        e.formula = r.child("chemicalFormula").map(|c| c.text()).filter(|s| !s.is_empty());
        e.mass = r.child("molecularWeight").and_then(|c| c.text().parse().ok());
        e.sequence = r.child("sequence").map(|c| c.text()).filter(|s| !s.is_empty());
    }
    if let Some((cid, vocab)) = ctx.targets(el, "cellularLocation").into_iter().next() {
        if p.compartment(&cid).is_none() {
            let term = vocab.child("term").map(|t| t.text()).filter(|s| !s.is_empty()).unwrap_or_else(|| cid.clone());
            p.compartments.push(Compartment { id: cid.clone(), name: term, size: None });
        }
        e.compartment = Some(cid);
    }
    // register before recursing into components
    p.entities.push(e);
    let comps: Vec<(String, &Element)> = ctx.targets(el, "component");
    let mut ids = Vec::new();
    for (cid, cel) in comps {
        if PHYSICAL.contains(&cel.local_name()) {
            ensure_entity(ctx, p, &cid, cel);
            ids.push(cid);
        }
    }
    if let Some(e) = p.entity_mut(id) {
        e.components = ids;
    }
}

/// Parse a BioPAX Level 3 document from a string.
pub fn read_str(xml: &str) -> Result<Pathway> {
    let root = Element::parse(xml)?;
    if root.local_name() != "RDF" {
        return Err(format_err(FMT, format!("root element is <{}>, expected <rdf:RDF>", root.name)));
    }
    if root.attrs.iter().any(|(_, v)| v.to_lowercase().contains("biopax-level2")) {
        return Err(format_err(FMT, "BioPAX Level 2 is not supported (only Level 3)"));
    }
    let base = root.attr("base").unwrap_or("").to_string();
    let mut ctx = Ctx { index: HashMap::new(), base };
    for e in root.elements() {
        if let Some(k) = Ctx::key_of(e) {
            // `rdf:about="<base>id"` is also reachable as `id` / `#id`
            if let Some(short) = k.strip_prefix(ctx.base.as_str()).filter(|_| !ctx.base.is_empty()) {
                ctx.index.entry(short.trim_start_matches('#').to_string()).or_insert(e);
            }
            ctx.index.insert(k, e);
        }
    }
    let mut p = Pathway { source: Format::BioPax, ..Default::default() };

    // pathway metadata: the first pathway that is not a component of another one
    let pathways: Vec<&Element> = root.children_named("Pathway").collect();
    let mut components: HashSet<String> = HashSet::new();
    for pw in &pathways {
        for (id, _) in ctx.targets(pw, "pathwayComponent") {
            components.insert(id);
        }
    }
    let top = pathways
        .iter()
        .find(|pw| Ctx::key_of(pw).is_none_or(|k| !components.contains(&k)))
        .or(pathways.first());
    if let Some(pw) = top {
        p.id = Ctx::key_of(pw).unwrap_or_else(|| "pathway".into());
        p.name = ctx.display_name(pw, &p.id);
        if let Some((_, bs)) = ctx.targets(pw, "organism").into_iter().next() {
            p.organism = Some(ctx.display_name(bs, ""));
            p.meta.xrefs.extend(ctx.xrefs(bs));
        }
        let m = &mut p.meta;
        m.xrefs.extend(ctx.xrefs(pw));
        m.license = pw.child("availability").map(|c| c.text()).filter(|s| !s.is_empty());
        m.data_source = ctx
            .targets(pw, "dataSource")
            .into_iter()
            .next()
            .map(|(_, ds)| ctx.display_name(ds, ""))
            .filter(|s| !s.is_empty());
        for c in pw.children_named("comment") {
            let text = c.text();
            if !text.is_empty() {
                m.comments.push(Comment { source: String::new(), text });
            }
        }
        p.title = pw.child("standardName").map(|c| c.text()).filter(|s| !s.is_empty() && *s != p.name);
    } else {
        p.id = "biopax".into();
        p.name = "biopax".into();
    }

    for e in root.elements() {
        if PHYSICAL.contains(&e.local_name()) {
            if let Some(k) = Ctx::key_of(e) {
                ensure_entity(&ctx, &mut p, &k, e);
            }
        }
    }

    let mut next_anon = 0usize;
    for e in root.elements().filter(|e| CONVERSIONS.contains(&e.local_name())) {
        let id = Ctx::key_of(e).unwrap_or_else(|| {
            next_anon += 1;
            format!("reaction_{next_anon}")
        });
        let direction = e.child("conversionDirection").map(|c| c.text()).unwrap_or_default();
        let mut r = Reaction::new(&id, direction == "REVERSIBLE");
        r.name = ctx.display_name(e, &id);
        r.xrefs = ctx.xrefs(e);
        let mut coeff: HashMap<String, f64> = HashMap::new();
        for (_, st) in ctx.targets(e, "participantStoichiometry") {
            if let (Some(pe), Some(c)) = (st.child("physicalEntity"), st.child("stoichiometricCoefficient")) {
                if let (Some((eid, _)), Ok(v)) = (ctx.target(pe), c.text().parse::<f64>()) {
                    coeff.insert(eid, v);
                }
            }
        }
        let side = |prop: &str, p: &mut Pathway| -> Vec<StoichRef> {
            let mut out = Vec::new();
            for (eid, el) in ctx.targets(e, prop) {
                if PHYSICAL.contains(&el.local_name()) {
                    ensure_entity(&ctx, p, &eid, el);
                    out.push(StoichRef::new(eid.clone(), coeff.get(&eid).copied().unwrap_or(1.0)));
                }
            }
            out
        };
        let left = side("left", &mut p);
        let right = side("right", &mut p);
        if direction == "RIGHT-TO-LEFT" {
            r.reactants = right;
            r.products = left;
            r.extra.insert("biopax_direction".into(), direction);
        } else {
            r.reactants = left;
            r.products = right;
        }
        if let Some(ec) = e.child("eCNumber") {
            let v = ec.text();
            if !v.is_empty() {
                r.xrefs.push(Xref::new("ec-code", v));
            }
        }
        p.reactions.push(r);
    }

    // controls → modifiers
    for c in root.elements().filter(|e| CONTROLS.contains(&e.local_name())) {
        let controllers: Vec<String> = ctx
            .targets(c, "controller")
            .into_iter()
            .filter(|(_, el)| PHYSICAL.contains(&el.local_name()))
            .map(|(id, el)| {
                ensure_entity(&ctx, &mut p, &id, el);
                id
            })
            .collect();
        for (rid, _) in ctx.targets(c, "controlled") {
            if let Some(r) = p.reaction_mut(&rid) {
                for m in &controllers {
                    if !r.modifiers.contains(m) {
                        r.modifiers.push(m.clone());
                    }
                }
            }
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
        .map(|c| if c.is_alphanumeric() || matches!(c, '_' | '-' | '.') { c } else { '_' })
        .collect();
    if !s.chars().next().is_some_and(|c| c.is_alphabetic() || c == '_') {
        s.insert(0, '_');
    }
    s
}

fn text_prop(name: &str, ty: &str, value: impl Into<String>) -> Element {
    Element::new(name)
        .with_attr("rdf:datatype", format!("{NS_XSD}{ty}"))
        .with_text(value)
}

fn resource(name: &str, id: &str) -> Element {
    Element::new(name).with_attr("rdf:resource", format!("#{id}"))
}

/// Serialise to a BioPAX Level 3 RDF/XML document.
pub fn write_string(p: &Pathway) -> Result<String> {
    let mut used: HashSet<String> = HashSet::new();
    let mut idmap: HashMap<String, String> = HashMap::new();
    let fresh = |raw: &str, used: &mut HashSet<String>| -> String {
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
        let id = fresh(&e.id, &mut used);
        idmap.insert(e.id.clone(), id);
    }
    for r in &p.reactions {
        let id = fresh(&r.id, &mut used);
        idmap.insert(r.id.clone(), id);
    }
    let pathway_id = fresh(if p.id.is_empty() { "pathway" } else { &p.id }, &mut used);

    let mut root = Element::new("rdf:RDF")
        .with_attr("xmlns:rdf", NS_RDF)
        .with_attr("xmlns:rdfs", NS_RDFS)
        .with_attr("xmlns:owl", NS_OWL)
        .with_attr("xmlns:xsd", NS_XSD)
        .with_attr("xmlns:bp", NS_BP)
        .with_attr("xml:base", "http://pathwaykit.example/biopax#");
    root.push(
        Element::new("owl:Ontology")
            .with_attr("rdf:about", "")
            .with_child(Element::new("owl:imports").with_attr("rdf:resource", NS_BP.trim_end_matches('#'))),
    );

    if let Some(org) = &p.organism {
        let bs = fresh("biosource", &mut used);
        root.push(
            Element::new("bp:BioSource")
                .with_attr("rdf:ID", bs.clone())
                .with_child(text_prop("bp:displayName", "string", org.clone())),
        );
        // linked from the pathway below
        idmap.insert("\u{0}organism".into(), bs);
    }

    let mut loc_ids: HashMap<String, String> = HashMap::new();
    for c in &p.compartments {
        let id = fresh(&format!("loc_{}", c.id), &mut used);
        loc_ids.insert(c.id.clone(), id.clone());
        root.push(
            Element::new("bp:CellularLocationVocabulary")
                .with_attr("rdf:ID", id)
                .with_child(text_prop("bp:term", "string", c.name.clone())),
        );
    }

    let mut xref_n = 0usize;
    let mut xref_el = |x: &Xref, used: &mut HashSet<String>, root: &mut Element| -> String {
        xref_n += 1;
        let id = fresh(&format!("xref_{xref_n}"), used);
        root.push(
            Element::new("bp:UnificationXref")
                .with_attr("rdf:ID", id.clone())
                .with_child(text_prop("bp:db", "string", x.db.clone()))
                .with_child(text_prop("bp:id", "string", x.id.clone())),
        );
        id
    };

    for e in &p.entities {
        let id = &idmap[&e.id];
        let mut el = Element::new(format!("bp:{}", class_of(e.kind))).with_attr("rdf:ID", id.clone());
        el.push(text_prop("bp:displayName", "string", e.label().to_string()));
        for s in &e.synonyms {
            el.push(text_prop("bp:name", "string", s.clone()));
        }
        if let Some(c) = &e.compartment {
            if let Some(l) = loc_ids.get(c) {
                el.push(resource("bp:cellularLocation", l));
            }
        }
        for x in &e.xrefs {
            let xid = xref_el(x, &mut used, &mut root);
            el.push(resource("bp:xref", &xid));
        }
        for c in &e.components {
            if let Some(cid) = idmap.get(c) {
                el.push(resource("bp:component", cid));
            }
        }
        if let Some(rc) = reference_class(e.kind).filter(|_| e.formula.is_some() || e.mass.is_some() || e.sequence.is_some()) {
            let rid = fresh(&format!("ref_{}", e.id), &mut used);
            let mut re = Element::new(format!("bp:{rc}")).with_attr("rdf:ID", rid.clone());
            if let Some(f) = &e.formula {
                re.push(text_prop("bp:chemicalFormula", "string", f.clone()));
            }
            if let Some(m) = e.mass {
                re.push(text_prop("bp:molecularWeight", "float", m.to_string()));
            }
            if let Some(s) = &e.sequence {
                re.push(text_prop("bp:sequence", "string", s.clone()));
            }
            root.push(re);
            el.push(resource("bp:entityReference", &rid));
        }
        root.push(el);
    }

    let mut comp_ids = Vec::new();
    for r in &p.reactions {
        let id = idmap[&r.id].clone();
        let mut el = Element::new("bp:BiochemicalReaction").with_attr("rdf:ID", id.clone());
        el.push(text_prop("bp:displayName", "string", r.label().to_string()));
        for s in &r.synonyms {
            el.push(text_prop("bp:name", "string", s.clone()));
        }
        for (prop, list) in [("bp:left", &r.reactants), ("bp:right", &r.products)] {
            for s in list {
                if let Some(eid) = idmap.get(&s.entity) {
                    el.push(resource(prop, eid));
                }
            }
        }
        el.push(text_prop(
            "bp:conversionDirection",
            "string",
            if r.reversible { "REVERSIBLE" } else { "LEFT-TO-RIGHT" },
        ));
        for (n, s) in r.reactants.iter().chain(&r.products).enumerate() {
            if (s.stoichiometry - 1.0).abs() < f64::EPSILON {
                continue;
            }
            if let Some(eid) = idmap.get(&s.entity) {
                let sid = fresh(&format!("stoich_{}_{n}", r.id), &mut used);
                root.push(
                    Element::new("bp:Stoichiometry")
                        .with_attr("rdf:ID", sid.clone())
                        .with_child(resource("bp:physicalEntity", eid))
                        .with_child(text_prop("bp:stoichiometricCoefficient", "float", s.stoichiometry.to_string())),
                );
                el.push(resource("bp:participantStoichiometry", &sid));
            }
        }
        for x in &r.xrefs {
            let xid = xref_el(x, &mut used, &mut root);
            el.push(resource("bp:xref", &xid));
        }
        root.push(el);
        for (n, m) in r.modifiers.iter().enumerate() {
            if let Some(mid) = idmap.get(m) {
                let cid = fresh(&format!("catalysis_{}_{n}", r.id), &mut used);
                root.push(
                    Element::new("bp:Catalysis")
                        .with_attr("rdf:ID", cid)
                        .with_child(resource("bp:controller", mid))
                        .with_child(resource("bp:controlled", &id)),
                );
            }
        }
        comp_ids.push(id);
    }

    let mut pw = Element::new("bp:Pathway").with_attr("rdf:ID", pathway_id);
    pw.push(text_prop("bp:displayName", "string", if p.name.is_empty() { p.id.clone() } else { p.name.clone() }));
    if let Some(t) = p.title.as_ref().filter(|t| !t.is_empty()) {
        pw.push(text_prop("bp:standardName", "string", t.clone()));
    }
    if let Some(bs) = idmap.get("\u{0}organism") {
        pw.push(resource("bp:organism", bs));
    }
    if let Some(ds) = &p.meta.data_source {
        let id = fresh("provenance", &mut used);
        root.push(
            Element::new("bp:Provenance")
                .with_attr("rdf:ID", id.clone())
                .with_child(text_prop("bp:displayName", "string", ds.clone())),
        );
        pw.push(resource("bp:dataSource", &id));
    }
    if let Some(l) = &p.meta.license {
        pw.push(text_prop("bp:availability", "string", l.clone()));
    }
    for c in &p.meta.comments {
        pw.push(text_prop("bp:comment", "string", c.text.clone()));
    }
    if let Some(d) = &p.meta.description {
        pw.push(text_prop("bp:comment", "string", d.clone()));
    }
    for x in &p.meta.xrefs {
        let id = xref_el(x, &mut used, &mut root);
        pw.push(resource("bp:xref", &id));
    }
    for c in comp_ids {
        pw.push(resource("bp:pathwayComponent", &c));
    }
    root.push(pw);
    root.to_document()
}

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}
