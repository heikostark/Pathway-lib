use pathwaykit::{fba::*, stoich::StoichMatrix, *};
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let x = read_file(&a[0]).unwrap();
    let j = read_file(&a[1]).unwrap();
    // SBML ids are prefixed M_/R_/G_ ; strip for comparison
    let norm = |s: &str| s.trim_start_matches("M_").trim_start_matches("R_").trim_start_matches("G_").to_string();
    let mut diff = 0;
    for rj in &j.reactions {
        let Some(rx) = x.reactions.iter().find(|r| norm(&r.id) == rj.id.replace("__", "_").trim_start_matches("R_")) .or_else(|| x.reactions.iter().find(|r| norm(&r.id) == rj.id)) else { diff += 1; if diff < 4 { println!("missing in xml: {}", rj.id); } continue; };
        let mut s1: Vec<_> = rx.reactants.iter().map(|s| (norm(&s.entity), s.stoichiometry)).collect(); s1.sort_by(|a,b| a.0.cmp(&b.0));
        let mut s2: Vec<_> = rj.reactants.iter().map(|s| (norm(&s.entity), s.stoichiometry)).collect(); s2.sort_by(|a,b| a.0.cmp(&b.0));
        if s1 != s2 || rx.lower_bound != rj.lower_bound || rx.upper_bound != rj.upper_bound || rx.objective != rj.objective {
            diff += 1; if diff < 4 { println!("diff {} {:?} {:?} / {:?} {:?}", rj.id, rx.lower_bound, rx.upper_bound, rj.lower_bound, rj.upper_bound); }
        }
    }
    println!("reaction differences xml vs json: {diff} of {}", j.reactions.len());
    let rules = x.reactions.iter().filter(|r| r.gene_rule.is_some()).count();
    println!("reactions with gene rules (xml): {rules}; sample: {:?}", x.reactions.iter().find_map(|r| r.gene_rule.clone().filter(|g| g.contains(" or ") && g.contains(" and "))));
    println!("objective rxns: {:?}", x.reactions.iter().filter(|r| r.objective != 0.0).map(|r| &r.id).collect::<Vec<_>>());
    println!("parameters left: {:?}", x.parameters);

    let s = StoichMatrix::from_pathway(&x);
    println!("S shape {:?} nnz {}", s.shape(), s.matrix.nnz());
    let t = Instant::now();
    match fba(&x, &FbaOptions::default()) {
        Ok(r) => println!("FBA objective {:.6} in {:?}; nonzero fluxes {}", r.objective, t.elapsed(), r.fluxes.values().filter(|v| v.abs() > 1e-9).count()),
        Err(e) => println!("FBA error {e} after {:?}", t.elapsed()),
    }
}
