use pathwaykit::fba::*;
use pathwaykit::graph;
use pathwaykit::stoich::StoichMatrix;
use pathwaykit::*;

/// Toy network:  → A (EX_A, boundary input) ; A → B (R1) ; B → C (R2) ; A → C (R3, bypass)
/// C → (EX_C, objective).  R1 and R2 each also yield 1 unit "byproduct"? keep it simple.
fn toy() -> Pathway {
    let mut p = Pathway::new("toy", "toy");
    for id in ["A", "B", "C"] {
        p.add_entity(Entity::new(id, id, EntityKind::Compound)).unwrap();
    }
    p.add_entity(Entity::new("g1", "g1", EntityKind::Gene)).unwrap();
    p.add_entity(Entity::new("g2", "g2", EntityKind::Gene)).unwrap();
    let mk = |id: &str, from: Option<&str>, to: Option<&str>, ub: f64| {
        let mut r = Reaction::new(id, false);
        if let Some(f) = from {
            r.reactants.push(StoichRef::new(f, 1.0));
        }
        if let Some(t) = to {
            r.products.push(StoichRef::new(t, 1.0));
        }
        r.upper_bound = Some(ub);
        r
    };
    p.add_reaction(mk("EX_A", None, Some("A"), 10.0)).unwrap();
    let mut r1 = mk("R1", Some("A"), Some("B"), 1000.0);
    r1.gene_rule = Some("g1".into());
    p.add_reaction(r1).unwrap();
    p.add_reaction(mk("R2", Some("B"), Some("C"), 1000.0)).unwrap();
    let mut r3 = mk("R3", Some("A"), Some("C"), 4.0);
    r3.gene_rule = Some("g2 or g1".into());
    p.add_reaction(r3).unwrap();
    p.add_reaction(mk("EX_C", Some("C"), None, 1000.0)).unwrap();
    p.set_objective("EX_C").unwrap();
    p
}

#[test]
fn fba_optimum_and_knockouts() {
    let p = toy();
    let r = fba(&p, &FbaOptions::default()).unwrap();
    assert!((r.objective - 10.0).abs() < 1e-6, "{r:?}");

    // knocking out R1 leaves only the capped bypass R3 (<= 4)
    let mut q = p.clone();
    q.knockout_reaction("R1").unwrap();
    assert!((fba(&q, &FbaOptions::default()).unwrap().objective - 4.0).abs() < 1e-6);

    // gene g1 disables R1 (rule: g1) but not R3 (g2 or g1)
    let mut q = p.clone();
    let blocked = q.knockout_gene("g1").unwrap();
    assert_eq!(blocked, vec!["R1"]);
    assert!((fba(&q, &FbaOptions::default()).unwrap().objective - 4.0).abs() < 1e-6);

    let ess = essential_reactions(&p, &FbaOptions::default(), 0.5).unwrap();
    assert!(ess.contains(&"EX_A".to_string()) && ess.contains(&"EX_C".to_string()));
    assert!(!ess.contains(&"R3".to_string()));
}

#[test]
fn fva_ranges() {
    let p = toy();
    let v = fva(&p, &FbaOptions::default(), 1.0).unwrap();
    let (lo, hi) = v["R3"];
    assert!(lo.abs() < 1e-6 && (hi - 4.0).abs() < 1e-6, "{lo} {hi}");
    let (lo, hi) = v["R1"];
    assert!((lo - 6.0).abs() < 1e-6 && (hi - 10.0).abs() < 1e-6, "{lo} {hi}");
}

#[test]
fn fba_errors() {
    let mut p = toy();
    for r in &mut p.reactions {
        r.objective = 0.0;
    }
    assert!(fba(&p, &FbaOptions::default()).is_err());
    let mut p = toy();
    p.set_bounds("EX_A", Some(0.0), Some(0.0)).unwrap();
    p.set_bounds("EX_C", Some(1.0), Some(5.0)).unwrap(); // must produce flux without input
    assert!(matches!(fba(&p, &FbaOptions::default()), Err(Error::Solver(_))));
}

#[test]
fn stoichiometry_linear_algebra() {
    let p = toy();
    let s = StoichMatrix::from_pathway(&p);
    assert_eq!(s.shape(), (3, 5));
    assert_eq!(s.rank(), 3);
    let ns = s.null_space();
    assert_eq!(ns.ncols(), 2); // two independent steady-state routes
    let dense = s.to_dense();
    assert!((dense * &ns).abs().max() < 1e-9);
    assert_eq!(s.conservation_relations().ncols(), 0);
    let rates = s.net_rates(&[10.0, 6.0, 6.0, 4.0, 10.0]);
    assert!(rates.iter().all(|x| x.abs() < 1e-9));
}

#[test]
fn graph_analysis() {
    let p = toy();
    let path = graph::shortest_path(&p, "A", "C", &[]).unwrap();
    assert_eq!(path.len(), 2);
    assert_eq!(path[1].1.as_deref(), Some("R3"));
    assert!(graph::shortest_path(&p, "C", "A", &[]).is_none());
    let comps = graph::connected_components(&p);
    assert_eq!(comps[0], vec!["A", "B", "C"]);
    assert_eq!(comps.len(), 3); // g1 and g2 are isolated
    let (have, fired) = graph::scope(&p, &["A"]);
    assert!(have.contains("C") && fired.contains("R2"));
    assert!(graph::cycles(&p, &[]).is_empty());
    let g = graph::bipartite_graph(&p);
    assert_eq!(g.node_count(), p.entities.len() + p.reactions.len());

    let mut q = p.clone();
    q.add_entity(Entity::new("D", "D", EntityKind::Compound)).unwrap();
    q.add_reaction({
        let mut r = Reaction::new("R4", false);
        r.reactants.push(StoichRef::new("C", 1.0));
        r.products.push(StoichRef::new("D", 1.0));
        r
    })
    .unwrap();
    let (only_prod, _only_cons) = graph::dead_ends(&q);
    assert_eq!(only_prod, vec!["D"]);
}

#[test]
fn edits_keep_references_consistent() {
    let mut p = toy();
    p.rename_entity("g1", "gene_one").unwrap();
    assert_eq!(p.reaction("R1").unwrap().gene_rule.as_deref(), Some("gene_one"));
    assert_eq!(p.reaction("R3").unwrap().gene_rule.as_deref(), Some("g2 or gene_one"));
    assert!(p.rename_entity("A", "B").is_err());
    p.validate().unwrap();

    // cannot remove a participating entity without cascade
    assert!(p.remove_entity("B", false).is_err());
    p.remove_entity("B", true).unwrap();
    assert!(p.reaction("R1").is_none() && p.reaction("R2").is_none());
    p.validate().unwrap();

    let removed = p.remove_orphans();
    assert!(removed.contains(&"gene_one".to_string()) || p.entity("gene_one").is_none());

    // stoichiometry / reversal / split
    let mut p = toy();
    p.set_stoichiometry("R1", "B", 2.0, true).unwrap();
    assert_eq!(p.reaction("R1").unwrap().products[0].stoichiometry, 2.0);
    p.set_stoichiometry("R1", "B", 0.0, true).unwrap();
    assert!(p.reaction("R1").unwrap().products.is_empty());
    p.set_stoichiometry("R1", "B", 1.0, true).unwrap();
    p.set_reversible("R2", true).unwrap();
    p.set_bounds("R2", Some(-3.0), Some(8.0)).unwrap();
    let (f, r) = p.split_reversible("R2").unwrap();
    assert_eq!(p.reaction(&f).unwrap().upper_bound, Some(8.0));
    assert_eq!(p.reaction(&r).unwrap().upper_bound, Some(3.0));
    assert_eq!(p.reaction(&r).unwrap().reactants[0].entity, "C");
    assert!(p.set_bounds("R1", Some(5.0), Some(1.0)).is_err());
    p.reverse_reaction("R3").unwrap();
    assert_eq!(p.reaction("R3").unwrap().reactants[0].entity, "C");
    p.validate().unwrap();
}

#[test]
fn merge_subpathway_prefix() {
    let a = toy();
    let sub = a.subpathway(&["R1", "R2"]).unwrap();
    assert_eq!(sub.reactions.len(), 2);
    assert!(sub.entity("g2").is_none());
    sub.validate().unwrap();

    let mut b = sub.clone();
    let (e, r) = b.merge(&a).unwrap();
    assert_eq!(r, 3);
    assert!(e >= 2);
    assert_eq!(b.reactions.len(), a.reactions.len());

    let mut c = toy();
    c.prefix_ids("m1_");
    assert!(c.entity("m1_A").is_some() && c.reaction("m1_R1").is_some());
    c.validate().unwrap();
    let mut d = toy();
    d.merge(&c).unwrap();
    assert_eq!(d.reactions.len(), 10);
}

#[test]
fn sequences_and_chemistry() {
    let mut p = Pathway::new("p", "p");
    p.add_entity(Entity::new("hsa:10", "gene10", EntityKind::Gene)).unwrap();
    p.add_entity(Entity::new("x", "other", EntityKind::Gene)).unwrap();
    let fa = b">hsa:10 some gene\nATGCGC\nGGCC\n>unrelated\nAAAA\n";
    let n = p.attach_fasta(&fa[..]).unwrap();
    assert_eq!(n, 1);
    assert_eq!(p.entity("hsa:10").unwrap().sequence.as_deref(), Some("ATGCGCGGCC"));
    assert!((seq::gc_content("ATGCGCGGCC") - 0.8).abs() < 1e-6);
    let mut out = Vec::new();
    assert_eq!(p.write_fasta(&mut out).unwrap(), 1);
    assert!(String::from_utf8(out).unwrap().starts_with(">hsa:10"));

    // BioPAX keeps sequences via the *Reference classes
    let q = read_str(&write_string(&p, Format::BioPax).unwrap()).unwrap();
    assert_eq!(q.entity("hsa_10").unwrap().sequence.as_deref(), Some("ATGCGCGGCC"));
}

#[test]
fn sdf_formula() {
    // water with explicit hydrogens, V2000
    let sdf = "water\n  test\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    0.9572    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.2400    0.9266    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  1  3  1  0\nM  END\n$$$$\n";
    let (f, m) = seq::formula_from_sdf(sdf).unwrap();
    assert_eq!(f, "H2O");
    assert!((m - 18.015).abs() < 0.05, "{m}");
    let mut p = Pathway::new("p", "p");
    p.add_entity(Entity::new("w", "water", EntityKind::Compound)).unwrap();
    p.attach_sdf("w", sdf).unwrap();
    assert_eq!(p.entity("w").unwrap().formula.as_deref(), Some("H2O"));
}

#[test]
fn bound_cap_option() {
    let mut p = toy();
    p.set_bounds("EX_A", Some(0.0), Some(1e6)).unwrap();
    let capped = FbaOptions { bound_cap: Some(100.0), ..Default::default() };
    assert!((fba(&p, &capped).unwrap().objective - 100.0).abs() < 1e-6);
}
