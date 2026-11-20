//! Quick tour: build a model, edit it, convert it, analyse it.
//! Run with `cargo run --example quickstart`.
use pathwaykit::{
    Compartment, Entity, EntityKind, Format, Pathway, Reaction, StoichRef, convert,
    fba::{FbaOptions, essential_reactions, fba, fva},
    graph, read_str, write_string,
    stoich::StoichMatrix,
};

fn main() -> pathwaykit::Result<()> {
    // 1. build a small model: ⇒ A → B → C ⇒  plus a bypass A → C
    let mut p = Pathway::new("toy", "Toy network");
    p.add_compartment(Compartment { id: "c".into(), name: "cytosol".into(), size: None })?;
    for id in ["A", "B", "C"] {
        let mut e = Entity::new(id, id, EntityKind::Compound);
        e.compartment = Some("c".into());
        p.add_entity(e)?;
    }
    p.add_entity(Entity::new("g1", "gene 1", EntityKind::Gene))?;

    let step = |id: &str, from: Option<&str>, to: Option<&str>, ub: f64| {
        let mut r = Reaction::new(id, false);
        r.reactants.extend(from.map(|f| StoichRef::new(f, 1.0)));
        r.products.extend(to.map(|t| StoichRef::new(t, 1.0)));
        r.upper_bound = Some(ub);
        r
    };
    p.add_reaction(step("EX_A", None, Some("A"), 10.0))?;
    let mut r1 = step("R1", Some("A"), Some("B"), 1000.0);
    r1.gene_rule = Some("g1".into());
    p.add_reaction(r1)?;
    p.add_reaction(step("R2", Some("B"), Some("C"), 1000.0))?;
    p.add_reaction(step("R3", Some("A"), Some("C"), 4.0))?;
    p.add_reaction(step("EX_C", Some("C"), None, 1000.0))?;
    p.set_objective("EX_C")?;
    p.validate()?;

    // 2. analyse
    let opts = FbaOptions::default();
    println!("max flux          : {:.1}", fba(&p, &opts)?.objective);
    println!("R3 flux range     : {:?}", fva(&p, &opts, 1.0)?["R3"]);
    println!("essential         : {:?}", essential_reactions(&p, &opts, 0.5)?);
    println!("path A -> C       : {:?}", graph::shortest_path(&p, "A", "C", &[]));
    let s = StoichMatrix::from_pathway(&p);
    println!("S {:?}, rank {}, steady-state modes {}", s.shape(), s.rank(), s.null_space().ncols());

    // 3. edit: knock out the gene, re-run
    let mut ko = p.clone();
    println!("blocked by g1 KO  : {:?}", ko.knockout_gene("g1")?);
    println!("max flux after KO : {:.1}", fba(&ko, &opts)?.objective);

    // 4. convert between formats
    let sbml = write_string(&p, Format::Sbml)?;
    let back = read_str(&sbml)?;
    println!("SBML roundtrip    : {} reactions", back.reactions.len());
    let biopax = convert(&sbml, Format::BioPax)?;
    println!("BioPAX document   : {} bytes", biopax.len());
    Ok(())
}
