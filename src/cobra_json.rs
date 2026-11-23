//! COBRA JSON model format (as used by COBRApy / BiGG) reader and writer, built on `serde_json`.

use crate::error::{Result, format_err};
use crate::model::*;
use serde_json::{Map, Value, json};
use std::path::Path;

const FMT: &str = "COBRA JSON";

fn annotation_xrefs(v: Option<&Value>) -> Vec<Xref> {
    let mut out = Vec::new();
    if let Some(Value::Object(m)) = v {
        for (db, val) in m {
            if db == "sbo" {
                continue;
            }
            match val {
                Value::String(s) => out.push(Xref::new(db.clone(), s.clone())),
                Value::Array(a) => out.extend(a.iter().filter_map(|x| x.as_str()).map(|s| Xref::new(db.clone(), s))),
                _ => {}
            }
        }
    }
    out
}

fn xrefs_annotation(xrefs: &[Xref]) -> Value {
    let mut m: Map<String, Value> = Map::new();
    for x in xrefs {
        let e = m.entry(x.db.clone()).or_insert_with(|| Value::Array(Vec::new()));
        if let Value::Array(a) = e {
            a.push(Value::String(x.id.clone()));
        }
    }
    Value::Object(m)
}

fn str_of(v: &Value, key: &str) -> Option<String> {
    v.get(key).and_then(Value::as_str).filter(|s| !s.is_empty()).map(str::to_string)
}

/// Parse a COBRA JSON document.
pub fn read_str(json_text: &str) -> Result<Pathway> {
    let root: Value = serde_json::from_str(json_text)?;
    let obj = root.as_object().ok_or_else(|| format_err(FMT, "top level must be an object"))?;
    let id = obj.get("id").and_then(Value::as_str).unwrap_or("model").to_string();
    let mut p = Pathway { id: id.clone(), name: obj.get("name").and_then(Value::as_str).unwrap_or(&id).to_string(), source: Format::CobraJson, ..Default::default() };

    p.meta.version = match obj.get("version") {
        Some(Value::String(s)) if !s.is_empty() => Some(s.clone()),
        Some(Value::Number(n)) => Some(n.to_string()),
        _ => None,
    };
    match obj.get("notes") {
        Some(Value::String(s)) if !s.is_empty() => p.meta.description = Some(s.clone()),
        Some(Value::Object(n)) => {
            for (k, v) in n {
                let text = match v {
                    Value::String(s) => s.clone(),
                    Value::Null => continue,
                    other => other.to_string(),
                };
                if k == "description" && p.meta.description.is_none() {
                    p.meta.description = Some(text);
                } else {
                    p.meta.comments.push(Comment { source: k.clone(), text });
                }
            }
        }
        _ => {}
    }
    p.meta.xrefs = annotation_xrefs(obj.get("annotation"));

    if let Some(Value::Object(c)) = obj.get("compartments") {
        for (cid, name) in c {
            p.compartments.push(Compartment { id: cid.clone(), name: name.as_str().unwrap_or(cid).to_string(), size: None });
        }
    }
    for m in obj.get("metabolites").and_then(Value::as_array).into_iter().flatten() {
        let mid = str_of(m, "id").ok_or_else(|| format_err(FMT, "metabolite without id"))?;
        let mut e = Entity::new(&mid, str_of(m, "name").unwrap_or_else(|| mid.clone()), EntityKind::Compound);
        e.compartment = str_of(m, "compartment");
        if let Some(c) = &e.compartment {
            if p.compartment(c).is_none() {
                p.compartments.push(Compartment { id: c.clone(), name: c.clone(), size: None });
            }
        }
        e.charge = m.get("charge").and_then(Value::as_f64).map(|v| v as i32);
        e.formula = str_of(m, "formula");
        e.xrefs = annotation_xrefs(m.get("annotation"));
        p.entities.push(e);
    }
    for g in obj.get("genes").and_then(Value::as_array).into_iter().flatten() {
        let gid = str_of(g, "id").ok_or_else(|| format_err(FMT, "gene without id"))?;
        let mut e = Entity::new(&gid, str_of(g, "name").unwrap_or_else(|| gid.clone()), EntityKind::Gene);
        e.xrefs = annotation_xrefs(g.get("annotation"));
        p.entities.push(e);
    }
    for r in obj.get("reactions").and_then(Value::as_array).into_iter().flatten() {
        let rid = str_of(r, "id").ok_or_else(|| format_err(FMT, "reaction without id"))?;
        let lb = r.get("lower_bound").and_then(Value::as_f64);
        let ub = r.get("upper_bound").and_then(Value::as_f64);
        let mut re = Reaction::new(&rid, lb.is_some_and(|l| l < 0.0));
        re.name = str_of(r, "name").unwrap_or_else(|| rid.clone());
        re.lower_bound = lb;
        re.upper_bound = ub;
        re.objective = r.get("objective_coefficient").and_then(Value::as_f64).unwrap_or(0.0);
        re.gene_rule = str_of(r, "gene_reaction_rule");
        re.xrefs = annotation_xrefs(r.get("annotation"));
        if let Some(s) = str_of(r, "subsystem") {
            re.extra.insert("subsystem".into(), s);
        }
        if let Some(Value::Object(ms)) = r.get("metabolites") {
            for (m, c) in ms {
                let c = c.as_f64().unwrap_or(0.0);
                if c < 0.0 {
                    re.reactants.push(StoichRef::new(m, -c));
                } else if c > 0.0 {
                    re.products.push(StoichRef::new(m, c));
                }
            }
        }
        p.reactions.push(re);
    }
    Ok(p)
}

pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    read_str(&std::fs::read_to_string(path)?)
}

/// Serialise to COBRA JSON.
pub fn write_string(p: &Pathway) -> Result<String> {
    let gene_ids: std::collections::HashSet<&str> = p
        .reactions
        .iter()
        .filter_map(|r| r.gene_rule.as_deref())
        .flat_map(|s| s.split(|c: char| c.is_whitespace() || c == '(' || c == ')'))
        .collect();
    let is_gene = |e: &Entity| e.kind == EntityKind::Gene && gene_ids.contains(e.id.as_str());
    let metabolites: Vec<Value> = p
        .entities
        .iter()
        .filter(|e| !is_gene(e) && e.kind != EntityKind::Gene)
        .map(|e| {
            let mut m = json!({"id": e.id, "name": e.label(), "annotation": xrefs_annotation(&e.xrefs)});
            if let Some(c) = &e.compartment { m["compartment"] = json!(c); }
            if let Some(c) = e.charge { m["charge"] = json!(c); }
            if let Some(f) = &e.formula { m["formula"] = json!(f); }
            m
        })
        .collect();
    let genes: Vec<Value> = p
        .entities
        .iter()
        .filter(|e| e.kind == EntityKind::Gene)
        .map(|e| json!({"id": e.id, "name": e.label(), "annotation": xrefs_annotation(&e.xrefs)}))
        .collect();
    let reactions: Vec<Value> = p
        .reactions
        .iter()
        .map(|r| {
            let mut ms = Map::new();
            for s in &r.reactants { *ms.entry(s.entity.clone()).or_insert(json!(0.0)) = json!(-s.stoichiometry); }
            for s in &r.products { *ms.entry(s.entity.clone()).or_insert(json!(0.0)) = json!(s.stoichiometry); }
            let (lb, ub) = r.bounds(1000.0);
            let mut o = json!({
                "id": r.id, "name": r.label(), "metabolites": ms,
                "lower_bound": lb, "upper_bound": ub,
                "gene_reaction_rule": r.gene_rule.clone().unwrap_or_default(),
                "annotation": xrefs_annotation(&r.xrefs),
            });
            if r.objective != 0.0 { o["objective_coefficient"] = json!(r.objective); }
            if let Some(s) = r.extra.get("subsystem") { o["subsystem"] = json!(s); }
            o
        })
        .collect();
    let comps: Map<String, Value> = p.compartments.iter().map(|c| (c.id.clone(), json!(c.name))).collect();
    let mut notes = Map::new();
    if let Some(d) = &p.meta.description {
        notes.insert("description".into(), json!(d));
    }
    for c in &p.meta.comments {
        if !c.source.is_empty() && c.source != "description" {
            notes.insert(c.source.clone(), json!(c.text));
        }
    }
    Ok(serde_json::to_string_pretty(&json!({
        "id": p.id, "name": p.name, "version": p.meta.version.clone().unwrap_or_else(|| "1".into()),
        "notes": notes, "annotation": xrefs_annotation(&p.meta.xrefs),
        "metabolites": metabolites, "reactions": reactions, "genes": genes, "compartments": comps,
    }))?)
}

pub fn write_file(p: &Pathway, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(p)?)?;
    Ok(())
}
