//! SBML reader and writer (Level 2/3 core, plus the FBC package: flux bounds, objectives,
//! gene products and gene-protein-reaction rules).
//!
//! Kinetic laws, rules, events and unit definitions are not interpreted. Flux bounds written
//! the COBRA/Level-2 way (`LOWER_BOUND` / `UPPER_BOUND` kinetic-law parameters) are understood.
//!
//! Limitation: when writing, a gene entity that appears in a gene rule is stored as an
//! `fbc:geneProduct`; such an entity cannot additionally be a `modifierSpeciesReference`.

use crate::error::{Result, format_err};
use crate::model::*;
use crate::xml::{Element, Node};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

const FMT: &str = "SBML";
const NS_FBC: &str = "http://www.sbml.org/sbml/level3/version1/fbc/version2";
const NS_RDF: &str = "http://www.w3.org/1999/02/22-rdf-syntax-ns#";
const NS_BQBIOL: &str = "http://biomodels.net/biology-qualifiers/";

fn sbo_to_kind(sbo: &str) -> EntityKind {
    match sbo {
        "SBO:0000252" => EntityKind::Protein,
        "SBO:0000243" => EntityKind::Gene,
        "SBO:0000250" => EntityKind::Rna,
        "SBO:0000253" => EntityKind::Complex,
        _ => EntityKind::Compound,
    }
}

fn kind_to_sbo(k: EntityKind) -> Option<&'static str> {
    match k {
        EntityKind::Protein | EntityKind::Enzyme => Some("SBO:0000252"),
        EntityKind::Gene => Some("SBO:0000243"),
        EntityKind::Rna => Some("SBO:0000250"),
        EntityKind::Complex => Some("SBO:0000253"),
        EntityKind::Compound => Some("SBO:0000247"),
        _ => None,
    }
}

// ───────────────────────── gene rules ─────────────────────────

#[derive(Debug, Clone, PartialEq)]
enum Rule {
    Ref(String),
    And(Vec<Rule>),
    Or(Vec<Rule>),
}

fn tokenize(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    for ch in s.chars() {
        match ch {
            '(' | ')' => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
                out.push(ch.to_string());
            }
            c if c.is_whitespace() => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            }
            c => cur.push(c),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn is_kw(t: &str, kw: &str) -> bool {
    t.eq_ignore_ascii_case(kw)
}

fn parse_or(t: &[String], i: &mut usize) -> Result<Rule> {
    let mut parts = vec![parse_and(t, i)?];
    while *i < t.len() && is_kw(&t[*i], "or") {
        *i += 1;
        parts.push(parse_and(t, i)?);
    }
    Ok(if parts.len() == 1 { parts.pop().unwrap() } else { Rule::Or(parts) })
}

fn parse_and(t: &[String], i: &mut usize) -> Result<Rule> {
    let mut parts = vec![parse_atom(t, i)?];
    while *i < t.len() && is_kw(&t[*i], "and") {
        *i += 1;
        parts.push(parse_atom(t, i)?);
    }
    Ok(if parts.len() == 1 { parts.pop().unwrap() } else { Rule::And(parts) })
}

fn parse_atom(t: &[String], i: &mut usize) -> Result<Rule> {
    let tok = t.get(*i).ok_or_else(|| format_err(FMT, "unexpected end of gene rule"))?;
    *i += 1;
    match tok.as_str() {
        "(" => {
            let r = parse_or(t, i)?;
            if t.get(*i).map(String::as_str) != Some(")") {
                return Err(format_err(FMT, "missing ')' in gene rule"));
            }
            *i += 1;
            Ok(r)
        }
        ")" => Err(format_err(FMT, "unexpected ')' in gene rule")),
        x if is_kw(x, "and") || is_kw(x, "or") => Err(format_err(FMT, "misplaced operator in gene rule")),
        x => Ok(Rule::Ref(x.to_string())),
    }
}

fn parse_rule(s: &str) -> Result<Rule> {
    let t = tokenize(s);
    let mut i = 0;
    let r = parse_or(&t, &mut i)?;
    if i != t.len() {
        return Err(format_err(FMT, format!("trailing tokens in gene rule '{s}'")));
    }
    Ok(r)
}

fn rule_refs(r: &Rule, out: &mut Vec<String>) {
    match r {
        Rule::Ref(x) => out.push(x.clone()),
        Rule::And(v) | Rule::Or(v) => v.iter().for_each(|c| rule_refs(c, out)),
    }
}

fn rule_to_element(r: &Rule, map: &HashMap<String, String>) -> Element {
    match r {
        Rule::Ref(x) => Element::new("fbc:geneProductRef")
            .with_attr("fbc:geneProduct", map.get(x).cloned().unwrap_or_else(|| x.clone())),
        Rule::And(v) | Rule::Or(v) => {
            let mut e = Element::new(if matches!(r, Rule::And(_)) { "fbc:and" } else { "fbc:or" });
            for c in v {
                e.push(rule_to_element(c, map));
            }
            e
        }
    }
}

fn element_to_rule(e: &Element) -> Option<String> {
    fn go(e: &Element, parent_and: bool) -> Option<String> {
        match e.local_name() {
            "geneProductRef" => e.attr("geneProduct").map(str::to_string),
            op @ ("and" | "or") => {
                let parts: Vec<String> = e.elements().filter_map(|c| go(c, op == "and")).collect();
                if parts.is_empty() {
                    return None;
                }
                let joined = parts.join(&format!(" {op} "));
                Some(if parts.len() > 1 && parent_and && op == "or" { format!("({joined})") } else { joined })
            }
            _ => None,
        }
    }
    let inner = e.elements().next()?;
    go(inner, false)
}

// ───────────────────────── annotations ─────────────────────────

fn parse_resource(res: &str) -> Xref {
    for prefix in ["https://identifiers.org/", "http://identifiers.org/"] {
        if let Some(rest) = res.strip_prefix(prefix) {
            if let Some((db, id)) = rest.split_once('/') {
                return Xref::new(db, id);
            }
        }
    }
    if let Some(rest) = res.strip_prefix("urn:miriam:") {
        if let Some((db, id)) = rest.split_once(':') {
            return Xref::new(db, id);
        }
    }
    Xref::new("url", res)
}

fn xrefs_of(e: &Element) -> Vec<Xref> {
    let Some(ann) = e.child("annotation") else { return Vec::new() };
    ann.descendants()
        .into_iter()
        .filter(|d| d.local_name() == "li")
        .filter_map(|d| d.attr("resource"))
        .map(parse_resource)
        .collect()
}

fn annotation(meta: &str, xrefs: &[Xref]) -> Option<Element> {
    if xrefs.is_empty() {
        return None;
    }
    let mut bag = Element::new("rdf:Bag");
    for x in xrefs {
        let uri = if x.db == "url" { x.id.clone() } else { format!("https://identifiers.org/{}/{}", x.db, x.id) };
        bag.push(Element::new("rdf:li").with_attr("rdf:resource", uri));
    }
    let desc = Element::new("rdf:Description")
        .with_attr("rdf:about", format!("#{meta}"))
        .with_child(Element::new("bqbiol:is").with_child(bag));
    let rdf = Element::new("rdf:RDF")
        .with_attr("xmlns:rdf", NS_RDF)
        .with_attr("xmlns:bqbiol", NS_BQBIOL)
        .with_child(desc);
    Some(Element::new("annotation").with_child(rdf))
}

const NS_DC: &str = "http://purl.org/dc/elements/1.1/";
const NS_DCTERMS: &str = "http://purl.org/dc/terms/";
const NS_VCARD: &str = "http://www.w3.org/2001/vcard-rdf/3.0#";
const MODEL_META: &str = "model_meta";

/// Bring a date into W3CDTF (as SBML requires); `None` if the notation is not understood.
fn to_w3cdtf(s: &str) -> Option<String> {
    let s = s.trim();
    let b = s.as_bytes();
    if b.len() >= 4 && b[..4].iter().all(u8::is_ascii_digit) && s.get(4..5) == Some("-") {
        return Some(s.to_string());
    }
    // M/D/YYYY
    let parts: Vec<&str> = s.split('/').collect();
    if let [m, d, y] = parts[..] {
        if let (Ok(m), Ok(d), Ok(y)) = (m.parse::<u32>(), d.parse::<u32>(), y.trim().parse::<u32>()) {
            return Some(format!("{y:04}-{m:02}-{d:02}"));
        }
    }
    // Mon D, YYYY [HH:MM:SS [+ZZZZ]]
    let mut it = s.split_whitespace();
    let mon = it.next()?;
    let months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    let m = months.iter().position(|x| mon.starts_with(x))? + 1;
    let d: u32 = it.next()?.trim_end_matches(',').parse().ok()?;
    let y: u32 = it.next()?.parse().ok()?;
    let mut out = format!("{y:04}-{m:02}-{d:02}");
    if let Some(t) = it.next() {
        out.push_str(&format!("T{t}"));
        match it.next() {
            Some(z) if z.len() == 5 && (z.starts_with('+') || z.starts_with('-')) => {
                out.push_str(&format!("{}:{}", &z[..3], &z[3..]));
            }
            _ => out.push('Z'),
        }
    }
    Some(out)
}

/// Notes, creators, dates and cross-references of the `<model>` element.
fn read_model_meta(model: &Element, p: &mut Pathway) {
    if let Some(n) = model.child("notes") {
        let paras: Vec<String> = n.descendants().into_iter().filter(|d| d.local_name() == "p").map(|d| d.text()).filter(|t| !t.is_empty()).collect();
        let text = if paras.is_empty() { n.descendants().into_iter().map(|d| d.text()).collect::<Vec<_>>().join(" ").trim().to_string() } else { paras.join("\n") };
        let text = if text.is_empty() { n.text() } else { text };
        if !text.is_empty() {
            p.meta.description = Some(text);
        }
    }
    if let Some(ann) = model.child("annotation") {
        let w3c = |e: &Element| e.descendants().into_iter().find(|d| d.local_name() == "W3CDTF").map(|d| d.text()).filter(|t| !t.is_empty());
        for d in ann.descendants() {
            match d.local_name() {
                "created" => p.meta.created = w3c(d).or(p.meta.created.take()),
                "modified" => p.meta.last_modified = w3c(d).or(p.meta.last_modified.take()),
                "creator" => {
                    for li in d.descendants().into_iter().filter(|x| x.local_name() == "li") {
                        let field = |n: &str| li.descendants().into_iter().find(|x| x.local_name().eq_ignore_ascii_case(n)).map(|x| x.text()).filter(|t| !t.is_empty());
                        let name = [field("Given"), field("Family")].into_iter().flatten().collect::<Vec<_>>().join(" ");
                        let name = if name.is_empty() { field("Orgname").unwrap_or_default() } else { name };
                        if !name.is_empty() {
                            p.meta.authors.push(name);
                        }
                        if p.meta.email.is_none() {
                            p.meta.email = field("EMAIL");
                        }
                    }
                }
                _ => {}
            }
        }
    }
    p.meta.xrefs = xrefs_of(model);
}

fn model_annotation(p: &Pathway) -> Option<Element> {
    let m = &p.meta;
    let created = m.created.as_deref().and_then(to_w3cdtf);
    let modified = m.last_modified.as_deref().and_then(to_w3cdtf);
    if m.authors.is_empty() && created.is_none() && modified.is_none() && m.xrefs.is_empty() {
        return None;
    }
    let mut desc = Element::new("rdf:Description").with_attr("rdf:about", format!("#{MODEL_META}"));
    if !m.authors.is_empty() {
        let mut bag = Element::new("rdf:Bag");
        for (i, a) in m.authors.iter().enumerate() {
            let (given, family) = a.rsplit_once(' ').unwrap_or(("", a.as_str()));
            let mut name = Element::new("vCard:N");
            name.push(Element::new("vCard:Family").with_text(family));
            if !given.is_empty() {
                name.push(Element::new("vCard:Given").with_text(given));
            }
            let mut li = Element::new("rdf:li").with_attr("rdf:parseType", "Resource").with_child(name);
            if let (0, Some(e)) = (i, &m.email) {
                li.push(Element::new("vCard:EMAIL").with_text(e.clone()));
            }
            bag.push(li);
        }
        desc.push(Element::new("dc:creator").with_child(bag));
    }
    for (tag, v) in [("dcterms:created", created), ("dcterms:modified", modified)] {
        if let Some(v) = v {
            desc.push(Element::new(tag).with_attr("rdf:parseType", "Resource").with_child(Element::new("dcterms:W3CDTF").with_text(v)));
        }
    }
    for (tag, taxon) in [("bqbiol:hasTaxon", true), ("bqbiol:is", false)] {
        let mut bag = Element::new("rdf:Bag");
        for x in m.xrefs.iter().filter(|x| (x.db == "taxonomy") == taxon) {
            let uri = if x.db == "url" { x.id.clone() } else { format!("https://identifiers.org/{}/{}", x.db, x.id) };
            bag.push(Element::new("rdf:li").with_attr("rdf:resource", uri));
        }
        if bag.elements().next().is_some() {
            desc.push(Element::new(tag).with_child(bag));
        }
    }
    let rdf = Element::new("rdf:RDF")
        .with_attr("xmlns:rdf", NS_RDF)
        .with_attr("xmlns:dc", NS_DC)
        .with_attr("xmlns:dcterms", NS_DCTERMS)
        .with_attr("xmlns:vCard", NS_VCARD)
        .with_attr("xmlns:bqbiol", NS_BQBIOL)
        .with_child(desc);
    Some(Element::new("annotation").with_child(rdf))
}

fn model_notes(text: &str) -> Element {
    let mut body = Element::new("body").with_attr("xmlns", "http://www.w3.org/1999/xhtml");
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        body.push(Element::new("p").with_text(line.trim()));
    }
    Element::new("notes").with_child(body)
}

// ───────────────────────── reading ─────────────────────────

fn num(e: &Element, key: &str) -> Option<f64> {
    e.attr(key).and_then(|v| v.trim().parse().ok())
}

fn flag(e: &Element, key: &str) -> bool {
    matches!(e.attr(key), Some("true" | "1"))
}

/// Parse an SBML document from a string.
pub fn read_str(xml: &str) -> Result<Pathway> {
    let root = Element::parse(xml)?;
    if root.local_name() != "sbml" {
        return Err(format_err(FMT, format!("root element is <{}>, expected <sbml>", root.name)));
    }
    let model = root.child("model").ok_or_else(|| format_err(FMT, "missing <model>"))?;
    let mut p = Pathway {
        id: model.attr("id").unwrap_or("model").to_string(),
        name: model.attr("name").or(model.attr("id")).unwrap_or("model").to_string(),
        source: Format::Sbml,
        ..Default::default()
    };
    read_model_meta(model, &mut p);
    if let (Some(l), Some(v)) = (root.attr("level"), root.attr("version")) {
        p.extra.insert("sbml_level_version".into(), format!("{l}.{v}"));
    }

    // parameters first: flux bounds refer to them
    let mut params: BTreeMap<String, f64> = BTreeMap::new();
    if let Some(l) = model.child("listOfParameters") {
        for q in l.children_named("parameter") {
            if let (Some(id), Some(v)) = (q.attr("id"), num(q, "value")) {
                params.insert(id.to_string(), v);
            }
        }
    }
    let mut consumed: HashSet<String> = HashSet::new();

    if let Some(l) = model.child("listOfCompartments") {
        for c in l.children_named("compartment") {
            let id = c.attr("id").ok_or_else(|| format_err(FMT, "<compartment> without id"))?;
            p.compartments.push(Compartment {
                id: id.to_string(),
                name: c.attr("name").unwrap_or(id).to_string(),
                size: num(c, "size"),
            });
        }
    }

    if let Some(l) = model.child("listOfSpecies") {
        for s in l.children_named("species") {
            let id = s.attr("id").ok_or_else(|| format_err(FMT, "<species> without id"))?;
            let mut e = Entity::new(id, s.attr("name").unwrap_or(id), sbo_to_kind(s.attr("sboTerm").unwrap_or("")));
            e.compartment = s.attr("compartment").map(str::to_string);
            if let Some(v) = num(s, "initialAmount") {
                e.initial_amount = Some(v);
            } else if let Some(v) = num(s, "initialConcentration") {
                e.initial_amount = Some(v);
                e.extra.insert("sbml_initial".into(), "concentration".into());
            }
            e.charge = s.attr("charge").and_then(|v| v.trim().parse::<f64>().ok()).map(|v| v as i32);
            e.formula = s.attr("chemicalFormula").map(str::to_string);
            e.boundary = flag(s, "boundaryCondition");
            e.xrefs = xrefs_of(s);
            p.entities.push(e);
        }
    }

    if let Some(l) = model.child("listOfGeneProducts") {
        for g in l.children_named("geneProduct") {
            let id = g.attr("id").ok_or_else(|| format_err(FMT, "<geneProduct> without id"))?;
            let name = g.attr("name").or(g.attr("label")).unwrap_or(id);
            let mut e = Entity::new(id, name, EntityKind::Gene);
            if let Some(label) = g.attr("label") {
                e.extra.insert("fbc_label".into(), label.to_string());
            }
            e.xrefs = xrefs_of(g);
            p.entities.push(e);
        }
    }

    if let Some(l) = model.child("listOfReactions") {
        for re in l.children_named("reaction") {
            let id = re.attr("id").ok_or_else(|| format_err(FMT, "<reaction> without id"))?;
            let mut r = Reaction::new(id, re.attr("reversible").map(|v| v == "true" || v == "1").unwrap_or(true));
            r.name = re.attr("name").unwrap_or(id).to_string();
            r.xrefs = xrefs_of(re);
            for (list, is_reactant) in [("listOfReactants", true), ("listOfProducts", false)] {
                if let Some(l) = re.child(list) {
                    for sr in l.children_named("speciesReference") {
                        let sp = sr.attr("species").ok_or_else(|| format_err(FMT, "speciesReference without species"))?;
                        let st = StoichRef::new(sp, num(sr, "stoichiometry").unwrap_or(1.0));
                        if is_reactant { r.reactants.push(st) } else { r.products.push(st) }
                    }
                }
            }
            if let Some(l) = re.child("listOfModifiers") {
                for m in l.children_named("modifierSpeciesReference") {
                    if let Some(sp) = m.attr("species") {
                        r.modifiers.push(sp.to_string());
                    }
                }
            }
            for (key, slot) in [("lowerFluxBound", &mut r.lower_bound), ("upperFluxBound", &mut r.upper_bound)] {
                if let Some(pid) = re.attr(key) {
                    if let Some(v) = params.get(pid) {
                        *slot = Some(*v);
                        consumed.insert(pid.to_string());
                    }
                }
            }
            // COBRA style Level-2 bounds
            if let Some(kl) = re.child("kineticLaw").and_then(|k| k.child("listOfParameters")) {
                for q in kl.children_named("parameter") {
                    let v = num(q, "value");
                    match q.attr("id") {
                        Some("LOWER_BOUND") => r.lower_bound = v,
                        Some("UPPER_BOUND") => r.upper_bound = v,
                        Some("OBJECTIVE_COEFFICIENT") => r.objective = v.unwrap_or(0.0),
                        _ => {}
                    }
                }
            }
            if let Some(g) = re.child("geneProductAssociation") {
                r.gene_rule = element_to_rule(g);
            }
            p.reactions.push(r);
        }
    }

    // objectives (active objective, else first)
    if let Some(l) = model.child("listOfObjectives") {
        let active = l.attr("activeObjective");
        let obj = l
            .children_named("objective")
            .find(|o| Some(o.attr("id").unwrap_or("")) == active)
            .or_else(|| l.children_named("objective").next());
        if let Some(o) = obj {
            if let Some(t) = o.attr("type") {
                p.extra.insert("sbml_objective_sense".into(), t.to_string());
            }
            if let Some(fl) = o.child("listOfFluxObjectives") {
                for fo in fl.children_named("fluxObjective") {
                    if let (Some(rid), Some(c)) = (fo.attr("reaction"), num(fo, "coefficient")) {
                        if let Some(r) = p.reaction_mut(rid) {
                            r.objective = c;
                        }
                    }
                }
            }
        }
    }

    p.parameters = params.into_iter().filter(|(k, _)| !consumed.contains(k)).collect();
    Ok(p)
}

pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    read_str(&std::fs::read_to_string(path)?)
}

// ───────────────────────── writing ─────────────────────────

#[derive(Default)]
struct Ids {
    used: HashSet<String>,
    map: HashMap<String, String>,
}

impl Ids {
    fn assign(&mut self, raw: &str) -> String {
        if let Some(v) = self.map.get(raw) {
            return v.clone();
        }
        let base = sanitize(raw);
        let mut id = base.clone();
        let mut n = 2;
        while self.used.contains(&id) {
            id = format!("{base}_{n}");
            n += 1;
        }
        self.used.insert(id.clone());
        self.map.insert(raw.to_string(), id.clone());
        id
    }
}

/// Turn an arbitrary string into a valid SBML `SId`.
fn sanitize(raw: &str) -> String {
    let mut s: String = raw.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    if s.is_empty() || s.chars().next().is_some_and(|c| c.is_ascii_digit()) {
        s.insert(0, '_');
    }
    s
}

fn fmt_num(v: f64) -> String {
    v.to_string()
}

/// Serialise to an SBML Level 3 Version 1 document with the FBC package (version 2).
pub fn write_string(p: &Pathway) -> Result<String> {
    // unique, valid ids for everything that lives in the global SId namespace
    let mut ids = Ids::default();
    let mut rule_genes: Vec<String> = Vec::new();
    let mut rules: HashMap<String, Rule> = HashMap::new();
    for r in &p.reactions {
        if let Some(text) = r.gene_rule.as_deref().filter(|t| !t.trim().is_empty()) {
            let rule = parse_rule(text)?;
            rule_refs(&rule, &mut rule_genes);
            rules.insert(r.id.clone(), rule);
        }
    }
    let gene_set: HashSet<&str> = rule_genes.iter().map(String::as_str).collect();
    let is_gene_product = |e: &Entity| e.kind == EntityKind::Gene && gene_set.contains(e.id.as_str());

    let need_default_comp = p.entities.iter().any(|e| e.compartment.is_none() && !is_gene_product(e));
    let mut comp_ids: Vec<(String, &Compartment)> = Vec::new();
    for c in &p.compartments {
        let id = ids.assign(&c.id);
        comp_ids.push((id, c));
    }
    let default_comp = if need_default_comp && p.compartment("default").is_none() {
        Some(ids.assign("default"))
    } else {
        None
    };
    let default_comp_id = default_comp.clone().or_else(|| ids.map.get("default").cloned());
    for e in &p.entities {
        ids.assign(&e.id);
    }
    for r in &p.reactions {
        ids.assign(&r.id);
    }
    let model_id = ids.assign(&p.id);
    // gene ids referenced by rules but without an entity get their own geneProduct
    let mut extra_genes: Vec<String> = Vec::new();
    for g in &rule_genes {
        if p.entity(g).is_none() && !extra_genes.contains(g) {
            ids.assign(g);
            extra_genes.push(g.clone());
        }
    }
    let mut used = std::mem::take(&mut ids.used);
    let idmap = ids.map;
    let ent_id = |raw: &str| idmap.get(raw).cloned().unwrap_or_else(|| sanitize(raw));

    // flux bound parameters, deduplicated by value
    let mut params: Vec<(String, f64)> = Vec::new();
    for (k, v) in &p.parameters {
        let base = sanitize(k);
        let mut id = base.clone();
        let mut n = 2;
        while used.contains(&id) {
            id = format!("{base}_{n}");
            n += 1;
        }
        used.insert(id.clone());
        params.push((id, *v));
    }
    let mut bound_ids: HashMap<u64, String> = HashMap::new();
    let mut bound_id = |v: f64, params: &mut Vec<(String, f64)>, used: &mut HashSet<String>| -> String {
        if let Some(id) = bound_ids.get(&v.to_bits()) {
            return id.clone();
        }
        let mut n = bound_ids.len();
        let id = loop {
            let c = format!("bound_{n}");
            if !used.contains(&c) {
                break c;
            }
            n += 1;
        };
        used.insert(id.clone());
        params.push((id.clone(), v));
        bound_ids.insert(v.to_bits(), id.clone());
        id
    };

    let mut model = Element::new("model").with_attr("id", model_id.clone()).with_attr("name", p.name.clone());
    model.set_attr("fbc:strict", "false");
    if let Some(d) = p.meta.description.as_ref().filter(|d| !d.trim().is_empty()) {
        model.push(model_notes(d));
    }
    if let Some(a) = model_annotation(p) {
        model.set_attr("metaid", MODEL_META);
        model.push(a);
    }

    // reactions are built first (they allocate bound parameters)
    let mut lreact = Element::new("listOfReactions");
    for r in &p.reactions {
        let rid = ent_id(&r.id);
        let mut re = Element::new("reaction")
            .with_attr("id", rid.clone())
            .with_attr("name", r.label().to_string())
            .with_attr("reversible", r.reversible.to_string())
            .with_attr("fast", "false");
        if !r.xrefs.is_empty() {
            re.set_attr("metaid", format!("meta_{rid}"));
        }
        if let Some(lb) = r.lower_bound {
            re.set_attr("fbc:lowerFluxBound", bound_id(lb, &mut params, &mut used));
        }
        if let Some(ub) = r.upper_bound {
            re.set_attr("fbc:upperFluxBound", bound_id(ub, &mut params, &mut used));
        }
        if let Some(a) = annotation(&format!("meta_{rid}"), &r.xrefs) {
            re.push(a);
        }
        for (tag, list) in [("listOfReactants", &r.reactants), ("listOfProducts", &r.products)] {
            if list.is_empty() {
                continue;
            }
            let mut l = Element::new(tag);
            for s in list {
                l.push(
                    Element::new("speciesReference")
                        .with_attr("species", ent_id(&s.entity))
                        .with_attr("stoichiometry", fmt_num(s.stoichiometry))
                        .with_attr("constant", "true"),
                );
            }
            re.push(l);
        }
        let mods: Vec<&String> = r
            .modifiers
            .iter()
            .filter(|m| p.entity(m).is_some_and(|e| !is_gene_product(e)))
            .collect();
        if !mods.is_empty() {
            let mut l = Element::new("listOfModifiers");
            for m in mods {
                l.push(Element::new("modifierSpeciesReference").with_attr("species", ent_id(m)));
            }
            re.push(l);
        }
        if let Some(rule) = rules.get(&r.id) {
            re.push(Element::new("fbc:geneProductAssociation").with_child(rule_to_element(rule, &idmap)));
        }
        lreact.push(re);
    }

    // objectives
    let objective_reactions: Vec<&Reaction> = p.reactions.iter().filter(|r| r.objective != 0.0).collect();
    if !objective_reactions.is_empty() {
        let mut fl = Element::new("fbc:listOfFluxObjectives");
        for r in objective_reactions {
            fl.push(
                Element::new("fbc:fluxObjective")
                    .with_attr("fbc:reaction", ent_id(&r.id))
                    .with_attr("fbc:coefficient", fmt_num(r.objective)),
            );
        }
        let sense = p.extra.get("sbml_objective_sense").cloned().unwrap_or_else(|| "maximize".into());
        model.push(
            Element::new("fbc:listOfObjectives").with_attr("fbc:activeObjective", "obj").with_child(
                Element::new("fbc:objective")
                    .with_attr("fbc:id", "obj")
                    .with_attr("fbc:type", sense)
                    .with_child(fl),
            ),
        );
    }

    // gene products
    let mut genes = Element::new("fbc:listOfGeneProducts");
    for e in p.entities.iter().filter(|e| is_gene_product(e)) {
        let id = ent_id(&e.id);
        let label = e.extra.get("fbc_label").cloned().unwrap_or_else(|| e.id.clone());
        let mut g = Element::new("fbc:geneProduct")
            .with_attr("fbc:id", id.clone())
            .with_attr("fbc:label", label)
            .with_attr("fbc:name", e.label().to_string());
        if !e.xrefs.is_empty() {
            g.set_attr("metaid", format!("meta_{id}"));
            if let Some(a) = annotation(&format!("meta_{id}"), &e.xrefs) {
                g.push(a);
            }
        }
        genes.push(g);
    }
    for raw in &extra_genes {
        let id = ent_id(raw);
        genes.push(
            Element::new("fbc:geneProduct")
                .with_attr("fbc:id", id)
                .with_attr("fbc:label", raw.clone()),
        );
    }
    if genes.children.iter().any(|n| matches!(n, Node::Element(_))) {
        model.push(genes);
    }

    // compartments
    let mut lcomp = Element::new("listOfCompartments");
    for (id, c) in &comp_ids {
        let mut ce = Element::new("compartment")
            .with_attr("id", id.clone())
            .with_attr("name", c.name.clone())
            .with_attr("constant", "true");
        if let Some(s) = c.size {
            ce.set_attr("size", fmt_num(s));
        }
        lcomp.push(ce);
    }
    if let Some(id) = &default_comp {
        lcomp.push(
            Element::new("compartment")
                .with_attr("id", id.clone())
                .with_attr("name", "default")
                .with_attr("constant", "true"),
        );
    }
    if !lcomp.children.is_empty() {
        model.push(lcomp);
    }

    // species
    let mut lspec = Element::new("listOfSpecies");
    for e in p.entities.iter().filter(|e| !is_gene_product(e)) {
        let id = ent_id(&e.id);
        let comp = e
            .compartment
            .as_ref()
            .map(|c| ent_id(c))
            .or_else(|| default_comp_id.clone())
            .unwrap_or_else(|| "default".into());
        let mut s = Element::new("species")
            .with_attr("id", id.clone())
            .with_attr("name", e.label().to_string())
            .with_attr("compartment", comp)
            .with_attr("hasOnlySubstanceUnits", "false")
            .with_attr("boundaryCondition", e.boundary.to_string())
            .with_attr("constant", "false");
        if let Some(sbo) = kind_to_sbo(e.kind) {
            s.set_attr("sboTerm", sbo);
        }
        if let Some(a) = e.initial_amount {
            let key = if e.extra.get("sbml_initial").map(String::as_str) == Some("concentration") {
                "initialConcentration"
            } else {
                "initialAmount"
            };
            s.set_attr(key, fmt_num(a));
        }
        if let Some(f) = &e.formula {
            s.set_attr("fbc:chemicalFormula", f.clone());
        }
        if let Some(c) = e.charge {
            s.set_attr("fbc:charge", c.to_string());
        }
        if !e.xrefs.is_empty() {
            s.set_attr("metaid", format!("meta_{id}"));
            if let Some(a) = annotation(&format!("meta_{id}"), &e.xrefs) {
                s.push(a);
            }
        }
        lspec.push(s);
    }
    model.push(lspec);

    if !params.is_empty() {
        let mut lp = Element::new("listOfParameters");
        for (id, v) in &params {
            lp.push(
                Element::new("parameter")
                    .with_attr("id", id.clone())
                    .with_attr("value", fmt_num(*v))
                    .with_attr("constant", "true"),
            );
        }
        model.push(lp);
    }
    model.push(lreact);

    let root = Element::new("sbml")
        .with_attr("xmlns", "http://www.sbml.org/sbml/level3/version1/core")
        .with_attr("xmlns:fbc", NS_FBC)
        .with_attr("level", "3")
        .with_attr("version", "1")
        .with_attr("fbc:required", "false")
        .with_child(model);
    root.to_document()
}

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}
