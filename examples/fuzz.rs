//! Robustness check: truncated / corrupted inputs must produce Err or Ok, never panic.
use pathwaykit::*;
use std::panic::catch_unwind;
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    let mut n = 0usize; let mut panics = 0usize; let mut oks = 0usize;
    for ent in std::fs::read_dir(&dir).unwrap() {
        let path = ent.unwrap().path();
        if !path.is_file() { continue; }
        let txt = std::fs::read_to_string(&path).unwrap();
        let bytes = txt.as_bytes();
        let mut inputs: Vec<String> = Vec::new();
        for k in 1..60 { let cut = bytes.len() * k / 60; inputs.push(String::from_utf8_lossy(&bytes[..cut]).into_owned()); }
        // byte flips / deletions
        let mut seed = 12345u64;
        for _ in 0..80 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let mut b = bytes.to_vec();
            let i = (seed >> 33) as usize % b.len();
            match seed % 3 { 0 => b[i] = b'<', 1 => b[i] = b'"', _ => { b.remove(i); } }
            inputs.push(String::from_utf8_lossy(&b).into_owned());
        }
        for inp in inputs {
            n += 1;
            let r = catch_unwind(|| { if let Ok(p) = read_str(&inp) { let _ = p.validate(); for f in [Format::Kgml, Format::Sbml, Format::BioPax, Format::Gpml, Format::CobraJson] { let _ = write_string(&p, f); } true } else { false } });
            match r { Ok(true) => oks += 1, Ok(false) => {}, Err(_) => { panics += 1; println!("PANIC on mutation of {:?}", path.file_name().unwrap()); } }
        }
    }
    println!("inputs {n}, parsed-ok {oks}, panics {panics}");
}
