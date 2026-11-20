//! Prints FBA / FVA / rank / nullity for a COBRA-JSON file (cross-checked against scipy).
use pathwaykit::{fba::*, stoich::StoichMatrix, *};
fn main() {
    let p = read_file(std::env::args().nth(1).unwrap()).unwrap();
    let s = StoichMatrix::from_pathway(&p);
    let opts = FbaOptions::default();
    let f = fba(&p, &opts);
    let v = fva(&p, &opts, 1.0);
    println!("rank {} nullity {} conservation {}", s.rank(), s.null_space().ncols(), s.conservation_relations().ncols());
    match (f, v) {
        (Ok(f), Ok(v)) => {
            println!("fba {:.6}", f.objective);
            for (k, (lo, hi)) in v { println!("fva {k} {lo:.6} {hi:.6}"); }
        }
        (Err(e), _) | (_, Err(e)) => println!("error {e}"),
    }
}
