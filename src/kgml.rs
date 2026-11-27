//! KGML (KEGG Markup Language) reader and writer.
//!
//! Mapping to the common model:
//! * `<entry>` → [`Entity`] (id = entry id, name = KEGG identifiers such as `cpd:C00031`)
//! * `<reaction>` → [`Reaction`] (id = reaction name, e.g. `rn:R00299`; the enzyme entry
//!   referenced by the KGML `id` attribute becomes the modifier)
//! * `<relation>` → [`Relation`]

use crate::error::{Result, format_err};
use crate::model::*;
use crate::xml::Element;
use std::collections::{HashMap, HashSet};
use std::path::Path;

const FMT: &str = "KGML";

fn kind_from_type(t: &str) -> (EntityKind, Option<String>) {
    match t {
        "compound" => (EntityKind::Compound, None),
        "gene" => (EntityKind::Gene, None),
        "enzyme" => (EntityKind::Enzyme, None),
        "group" => (EntityKind::Group, None),
        "map" => (EntityKind::Map, None),
        "other" => (EntityKind::Other, None),
        // ortholog, brite, genes, ...: keep the original type for lossless writing
        other => (
            if other == "ortholog" { EntityKind::Gene } else { EntityKind::Other },
            Some(other.to_string()),
        ),
    }
}

fn type_from_kind(e: &Entity) -> String {
    if let Some(t) = e.extra.get("kgml_type") {
        return t.clone();
    }
    match e.kind {
        EntityKind::Compound => "compound",
        EntityKind::Gene | EntityKind::Rna | EntityKind::Protein => "gene",
        EntityKind::Enzyme => "enzyme",
        EntityKind::Group | EntityKind::Complex => "group",
        EntityKind::Map => "map",
        EntityKind::Other => "other",
    }
    .to_string()
}

/// Parse a KGML document from a string.
pub fn read_str(xml: &str) -> Result<Pathway> {
    let root = Element::parse(xml)?;
    if root.local_name() != "pathway" {
        return Err(format_err(FMT, format!("root element is <{}>, expected <pathway>", root.name)));
    }
    let mut p = Pathway {
        id: root.attr("number").or(root.attr("name")).unwrap_or("pathway").to_string(),
        name: root.attr("name").unwrap_or_default().to_string(),
        title: root.attr("title").map(str::to_string),
        organism: root.attr("org").map(str::to_string),
        source: Format::Kgml,
        ..Default::default()
    };
    if let Some(v) = root.attr("number") {
        p.extra.insert("kgml_number".into(), v.to_string());
    }
    p.meta.image = root.attr("image").map(str::to_string);
    p.meta.link = root.attr("link").map(str::to_string);
    // the KEGG header comment `<!-- Creation date: ... -->` is not part of the element tree
    p.meta.created = xml
        .split("<!--")
        .skip(1)
        .filter_map(|c| c.split("-->").next())
        .find_map(|c| c.trim().strip_prefix("Creation date:").map(|d| d.trim().to_string()))
        .filter(|d| !d.is_empty());

    for en in root.children_named("entry") {
        let id = en.attr("id").ok_or_else(|| format_err(FMT, "<entry> without id"))?;
        let name = en.attr("name").unwrap_or("undefined");
        let (kind, orig) = kind_from_type(en.attr("type").unwrap_or("other"));
        let mut e = Entity::new(id, name, kind);
        if let Some(t) = orig {
            e.extra.insert("kgml_type".into(), t);
        }
        for key in ["link", "reaction"] {
            if let Some(v) = en.attr(key) {
                e.extra.insert(format!("kgml_{key}"), v.to_string());
            }
        }
        if name != "undefined" {
            e.xrefs = kegg_xrefs(name);
        }
        if let Some(g) = en.child("graphics") {
            let f = |k: &str| g.attr(k).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0);
            e.graphics = Some(Graphics {
                label: g.attr("name").map(str::to_string),
                x: f("x"),
                y: f("y"),
                width: f("width"),
                height: f("height"),
                shape: g.attr("type").map(str::to_string),
                fg_color: g.attr("fgcolor").map(str::to_string),
                bg_color: g.attr("bgcolor").map(str::to_string),
            });
        }
        e.components = en
            .children_named("component")
            .filter_map(|c| c.attr("id").map(str::to_string))
            .collect();
        p.entities.push(e);
    }

    for rel in root.children_named("relation") {
        p.relations.push(Relation {
            from: rel.attr("entry1").unwrap_or_default().to_string(),
            to: rel.attr("entry2").unwrap_or_default().to_string(),
            kind: rel.attr("type").unwrap_or_default().to_string(),
            subtypes: rel
                .children_named("subtype")
                .map(|s| {
                    (
                        s.attr("name").unwrap_or_default().to_string(),
                        s.attr("value").unwrap_or_default().to_string(),
                    )
                })
                .collect(),
        });
    }

    let mut used: HashSet<String> = HashSet::new();
    for re in root.children_named("reaction") {
        let name = re.attr("name").unwrap_or_default().to_string();
        let entry = re.attr("id").map(str::to_string);
        let mut id = name.clone();
        if id.is_empty() || used.contains(&id) {
            let base = if id.is_empty() { format!("reaction_{}", entry.clone().unwrap_or_default()) } else { id };
            let mut n = 2;
            id = base.clone();
            while used.contains(&id) {
                id = format!("{base}#{n}");
                n += 1;
            }
        }
        used.insert(id.clone());
        let mut r = Reaction::new(&id, re.attr("type") == Some("reversible"));
        r.name = name.clone();
        r.xrefs = kegg_xrefs(&name);

        for (tag, is_substrate) in [("substrate", true), ("product", false)] {
            for s in re.children_named(tag) {
                let sid = s.attr("id").ok_or_else(|| format_err(FMT, format!("<{tag}> without id")))?;
                if p.entity(sid).is_none() {
                    // tolerate substrates without a matching entry
                    let mut e = Entity::new(sid, s.attr("name").unwrap_or(sid), EntityKind::Compound);
                    e.xrefs = kegg_xrefs(&e.name);
                    p.entities.push(e);
                }
                let sr = StoichRef::new(sid, 1.0);
                if is_substrate { r.reactants.push(sr) } else { r.products.push(sr) }
            }
        }
        if let Some(en) = entry {
            if p.entity(&en).is_some() {
                r.modifiers.push(en.clone());
            }
            r.extra.insert("kgml_entry".into(), en);
        }
        p.reactions.push(r);
    }
    Ok(p)
}

pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    read_str(&std::fs::read_to_string(path)?)
}

/// Map arbitrary entity ids to KGML's integer entry ids.
fn entry_ids(p: &Pathway) -> HashMap<String, String> {
    let numeric: Vec<Option<u32>> = p.entities.iter().map(|e| e.id.parse::<u32>().ok()).collect();
    let all_numeric = numeric.iter().all(Option::is_some);
    let unique = numeric.iter().flatten().collect::<HashSet<_>>().len() == numeric.len();
    if all_numeric && unique {
        p.entities.iter().map(|e| (e.id.clone(), e.id.clone())).collect()
    } else {
        p.entities.iter().enumerate().map(|(i, e)| (e.id.clone(), (i + 1).to_string())).collect()
    }
}

fn kegg_name(name: &str, xrefs: &[Xref]) -> String {
    if !name.trim().is_empty() && name.split_whitespace().all(|t| t.contains(':')) {
        return name.to_string();
    }
    let prefix = |db: &str| match db {
        "kegg.compound" => Some("cpd"),
        "kegg.glycan" => Some("gl"),
        "kegg.drug" => Some("dr"),
        "kegg.reaction" => Some("rn"),
        "ec-code" => Some("ec"),
        "kegg.orthology" => Some("ko"),
        "kegg.pathway" => Some("path"),
        _ => None,
    };
    let v: Vec<String> = xrefs
        .iter()
        .filter_map(|x| prefix(&x.db).map(|p| format!("{p}:{}", x.id)))
        .collect();
    if v.is_empty() {
        if name.is_empty() { "undefined".into() } else { name.to_string() }
    } else {
        v.join(" ")
    }
}

/// Serialise to a KGML document.
pub fn write_string(p: &Pathway) -> Result<String> {
    let ids = entry_ids(p);
    let mut root = Element::new("pathway");
    root.set_attr("name", if p.name.is_empty() { p.id.clone() } else { p.name.clone() });
    root.set_attr("org", p.organism.clone().unwrap_or_default());
    root.set_attr("number", p.extra.get("kgml_number").cloned().unwrap_or_else(|| p.id.clone()));
    if let Some(t) = &p.title {
        root.set_attr("title", t.clone());
    }
    for (key, v) in [("image", &p.meta.image), ("link", &p.meta.link)] {
        if let Some(v) = v {
            root.set_attr(key, v.clone());
        }
    }

    let mut next_id = p.entities.len() + 1;
    for e in &p.entities {
        let mut en = Element::new("entry")
            .with_attr("id", ids[&e.id].clone())
            .with_attr("name", kegg_name(&e.name, &e.xrefs))
            .with_attr("type", type_from_kind(e));
        for key in ["link", "reaction"] {
            if let Some(v) = e.extra.get(&format!("kgml_{key}")) {
                en.set_attr(key, v.clone());
            }
        }
        if let Some(g) = &e.graphics {
            let mut ge = Element::new("graphics");
            if let Some(l) = &g.label {
                ge.set_attr("name", l.clone());
            }
            if let Some(c) = &g.fg_color {
                ge.set_attr("fgcolor", c.clone());
            }
            if let Some(c) = &g.bg_color {
                ge.set_attr("bgcolor", c.clone());
            }
            ge.set_attr("type", g.shape.clone().unwrap_or_else(|| "rectangle".into()));
            ge.set_attr("x", g.x.to_string());
            ge.set_attr("y", g.y.to_string());
            ge.set_attr("width", g.width.to_string());
            ge.set_attr("height", g.height.to_string());
            en.push(ge);
        }
        for c in &e.components {
            if let Some(cid) = ids.get(c) {
                en.push(Element::new("component").with_attr("id", cid.clone()));
            }
        }
        root.push(en);
    }

    for rel in &p.relations {
        let mut re = Element::new("relation")
            .with_attr("entry1", ids.get(&rel.from).cloned().unwrap_or_else(|| rel.from.clone()))
            .with_attr("entry2", ids.get(&rel.to).cloned().unwrap_or_else(|| rel.to.clone()))
            .with_attr("type", rel.kind.clone());
        for (n, v) in &rel.subtypes {
            re.push(Element::new("subtype").with_attr("name", n.clone()).with_attr("value", v.clone()));
        }
        root.push(re);
    }

    let mut synthetic = Vec::new();
    for r in &p.reactions {
        let entry = r
            .modifiers
            .first()
            .and_then(|m| ids.get(m).cloned())
            .or_else(|| {
                r.extra
                    .get("kgml_entry")
                    .filter(|v| ids.values().any(|x| x == *v))
                    .cloned()
            })
            .unwrap_or_else(|| {
                // KGML requires an entry for every reaction: add a placeholder
                let id = next_id.to_string();
                next_id += 1;
                synthetic.push(
                    Element::new("entry")
                        .with_attr("id", id.clone())
                        .with_attr("name", "undefined")
                        .with_attr("type", "other"),
                );
                id
            });
        let mut re = Element::new("reaction")
            .with_attr("id", entry)
            .with_attr("name", kegg_name(&r.name, &r.xrefs))
            .with_attr("type", if r.reversible { "reversible" } else { "irreversible" });
        for (tag, list) in [("substrate", &r.reactants), ("product", &r.products)] {
            for s in list {
                let name = p
                    .entity(&s.entity)
                    .map(|e| kegg_name(&e.name, &e.xrefs))
                    .unwrap_or_else(|| s.entity.clone());
                re.push(
                    Element::new(tag)
                        .with_attr("id", ids.get(&s.entity).cloned().unwrap_or_else(|| s.entity.clone()))
                        .with_attr("name", name),
                );
            }
        }
        root.push(re);
    }
    // placeholder entries must precede reactions/relations to keep the DTD order
    if !synthetic.is_empty() {
        let first_non_entry = root
            .children
            .iter()
            .position(|n| matches!(n, crate::xml::Node::Element(e) if e.name != "entry"))
            .unwrap_or(root.children.len());
        for (i, s) in synthetic.into_iter().enumerate() {
            root.children.insert(first_non_entry + i, crate::xml::Node::Element(s));
        }
    }
    let doc = root.to_document()?;
    // Same header as KEGG's own files: XML declaration, DOCTYPE, creation-date comment.
    let (decl, rest) = doc.split_once('\n').unwrap_or((doc.as_str(), ""));
    let comment = match &p.meta.created {
        // "--" is not allowed inside XML comments
        Some(c) if !c.trim().is_empty() => format!("<!-- Creation date: {} -->\n", c.replace("--", "- -").trim()),
        _ => String::new(),
    };
    Ok(format!("{decl}\n{DOCTYPE}\n{comment}{rest}"))
}

/// DOCTYPE line of KGML 0.7.1, written by [`write_string`] and used by the format detection.
pub const DOCTYPE: &str = "<!DOCTYPE pathway SYSTEM \"http://www.genome.jp/kegg/xml/KGML_v0.7.1_.dtd\">";

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}
