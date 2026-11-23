//! Resolve KEGG ids with flat files: `cargo run --release --example resolve map.xml compound glycan reaction enzyme`
use pathwaykit::{KeggDb, ResolveOptions, read_file};

fn main() -> pathwaykit::Result<()> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let mut db = KeggDb::new();
    for f in &a[1..] {
        println!("{f}: {} entries", db.load_file(f)?);
    }
    let mut p = read_file(&a[0])?;
    let r = p.resolve_kegg_names(&db, &ResolveOptions::default());
    println!("{} entities + {} reactions resolved, {} names from labels, {} coefficients set", r.entities, r.reactions, r.labeled_from_graphics, r.stoichiometry_updated);
    println!("unresolved entities {:?}\nunresolved reactions {:?}", r.unresolved_entities, r.unresolved_reactions);
    for e in p.entities.iter().take(6) {
        println!("  {:<12} {:<28} -> {:?} {:?} {:?}", e.id, e.name, e.display_name, e.formula, e.mass);
    }
    for x in p.reactions.iter().take(4) {
        println!("  {:<6} {:<22} -> {:?} | {:?}", x.id, x.name, x.display_name, x.extra.get("equation"));
    }
    Ok(())
}
