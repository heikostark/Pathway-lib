use pathwaykit::{fba::*, *};
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let cap: f64 = a[1].parse().unwrap();
    let mut p = read_file(&a[0]).unwrap();
    for r in &mut p.reactions {
        let (lb, ub) = r.bounds(cap);
        r.lower_bound = Some(lb.max(-cap)); r.upper_bound = Some(ub.min(cap));
        if r.id.starts_with("EX_") { r.lower_bound = Some(-10.0); r.upper_bound = Some(cap); }
    }
    for id in &a[2..] {
        p.set_objective(id).unwrap();
        let t = std::time::Instant::now();
        match fba(&p, &FbaOptions::default()) { Ok(r) => println!("{id}: {:.6} ({:?})", r.objective, t.elapsed()), Err(e) => println!("{id}: error {e}") }
    }
}
