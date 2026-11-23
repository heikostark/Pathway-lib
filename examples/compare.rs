//! Read several model files and compare them with the first one:
//! `cargo run --release --example compare a.json b.xml c.mat`
use pathwaykit::{fba::{FbaOptions, fba}, read_file};
use std::collections::BTreeSet;

/// COBRA/SBML convention: `M_`, `R_`, `G_` prefixes are not part of the BiGG id.
fn bare(id: &str) -> String {
    for p in ["M_", "R_", "G_"] {
        if let Some(r) = id.strip_prefix(p) {
            return r.to_string();
        }
    }
    id.to_string()
}

fn main() -> pathwaykit::Result<()> {
    let files: Vec<String> = std::env::args().skip(1).collect();
    let models: Vec<_> = files.iter().map(|f| read_file(f)).collect::<Result<_, _>>()?;
    for (f, p) in files.iter().zip(&models) {
        let o = fba(p, &FbaOptions::default())?;
        println!("{:<60} {:?} id={} ents={} (genes {}) rxns={} comps={} S-nnz={} obj={:.6} valid={}", f.rsplit('/').next().unwrap(), p.source, p.id, p.entities.len(),
            p.entities.iter().filter(|e| e.kind == pathwaykit::EntityKind::Gene).count(), p.reactions.len(), p.compartments.len(),
            p.reactions.iter().map(|r| r.reactants.len() + r.products.len()).sum::<usize>(), o.objective, p.validate().is_ok());
    }
    let a = &models[0];
    for (f, b) in files.iter().zip(&models).skip(1) {
        let mut diffs = Vec::new();
        let ea: BTreeSet<_> = a.entities.iter().map(|e| bare(&e.id)).collect();
        let eb: BTreeSet<_> = b.entities.iter().map(|e| bare(&e.id)).collect();
        if ea != eb { diffs.push(format!("entity ids differ: only-a {:?} only-b {:?}", ea.difference(&eb).take(3).collect::<Vec<_>>(), eb.difference(&ea).take(3).collect::<Vec<_>>())); }
        for ra in &a.reactions {
            let Some(rb) = b.reaction(&ra.id).or_else(|| b.reaction(&format!("R_{}", ra.id))) else { diffs.push(format!("reaction {} missing", ra.id)); continue };
            let side = |v: &[pathwaykit::StoichRef]| { let mut x: Vec<_> = v.iter().map(|s| (bare(&s.entity), s.stoichiometry)).collect(); x.sort_by(|p, q| p.0.cmp(&q.0)); x };
            if side(&ra.reactants) != side(&rb.reactants) || side(&ra.products) != side(&rb.products) { diffs.push(format!("{}: stoichiometry", ra.id)); }
            if ra.bounds(1000.0) != rb.bounds(1000.0) { diffs.push(format!("{}: bounds {:?} vs {:?}", ra.id, ra.bounds(1000.0), rb.bounds(1000.0))); }
            if ra.objective != rb.objective { diffs.push(format!("{}: objective", ra.id)); }
            if ra.reversible != rb.reversible { diffs.push(format!("{}: reversible", ra.id)); }
            let norm = |r: &Option<String>| r.clone().unwrap_or_default().replace(['(', ')'], "").split_whitespace().filter(|t| *t != "and" && *t != "or").map(bare).collect::<BTreeSet<_>>();
            if norm(&ra.gene_rule) != norm(&rb.gene_rule) { diffs.push(format!("{}: gene rule {:?} vs {:?}", ra.id, ra.gene_rule, rb.gene_rule)); }
        }
        for ea in &a.entities {
            if let Some(eb) = b.entity(&ea.id).or_else(|| b.entity(&format!("M_{}", ea.id))).or_else(|| b.entity(&format!("G_{}", ea.id))) {
                if ea.formula != eb.formula { diffs.push(format!("{}: formula {:?} vs {:?}", ea.id, ea.formula, eb.formula)); }
                if ea.charge != eb.charge { diffs.push(format!("{}: charge {:?} vs {:?}", ea.id, ea.charge, eb.charge)); }
                if ea.name != eb.name { diffs.push(format!("{}: name {:?} vs {:?}", ea.id, ea.name, eb.name)); }
                if ea.compartment != eb.compartment { diffs.push(format!("{}: compartment {:?} vs {:?}", ea.id, ea.compartment, eb.compartment)); }
            }
        }
        println!("vs {}: {} differences", f.rsplit('/').next().unwrap(), diffs.len());
        for d in diffs.iter().take(500) { println!("    {d}"); }
    }
    Ok(())
}
