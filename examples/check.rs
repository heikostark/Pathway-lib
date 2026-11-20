use pathwaykit::*;
use std::time::Instant;
fn main() {
    for path in std::env::args().skip(1) {
        let t = Instant::now();
        let txt = std::fs::read_to_string(&path).unwrap();
        let name = path.rsplit('/').next().unwrap();
        let p = match read_str(&txt) {
            Ok(p) => p,
            Err(e) => { println!("{name}: READ ERROR {e}"); continue; }
        };
        let v = p.validate().err().map(|e| e.to_string());
        println!("{name}: {:?} ents={} rxns={} rels={} t={:?} validate={:?}", p.source, p.entities.len(), p.reactions.len(), p.relations.len(), t.elapsed(), v);
        for f in [Format::Kgml, Format::Sbml, Format::BioPax, Format::CobraJson] {
            if f == Format::Kgml && p.source != Format::Kgml { continue; }
            let t = Instant::now();
            match write_string(&p, f).and_then(|s| read_str(&s)) {
                Ok(q) => println!("   -> {f:?}: ents={} rxns={} rels={} t={:?}", q.entities.len(), q.reactions.len(), q.relations.len(), t.elapsed()),
                Err(e) => println!("   -> {f:?}: ERROR {e}"),
            }
        }
    }
}
