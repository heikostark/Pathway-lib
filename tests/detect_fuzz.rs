//! The header scanner must never panic, whatever the input looks like.
use pathwaykit::{detect_format_bytes, detect_format_info, read_str};

fn data(n: &str) -> String {
    std::fs::read_to_string(format!("{}/tests/data/{n}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

fn seeds() -> Vec<String> {
    let mut v = vec![
        r##"<?xml version="1.0"?><!DOCTYPE pathway SYSTEM "http://www.genome.jp/kegg/xml/KGML_v0.7.1_.dtd" [<!ENTITY a "b>">]><!-- c --><pathway name="p" org="o" number="1"><entry id="1"/></pathway>"##.to_string(),
        r#"<Pathway xmlns="http://pathvisio.org/GPML/2013a" Name="x"><Graphics/></Pathway>"#.to_string(),
        r#"<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1"/>"#.to_string(),
        r#"<rdf:RDF xmlns:rdf="r" xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#"/>"#.to_string(),
        "\u{feff}<?xml version='1.0'?>\n<üpathway é='ß'>ö</üpathway>".to_string(),
    ];
    for n in ["hsa00010.xml", "WP543_ketone_bodies.gpml"] {
        v.push(data(n).chars().take(3000).collect());
    }
    v
}

#[test]
fn every_prefix_of_every_header_is_handled() {
    for s in seeds() {
        let idx: Vec<usize> = s.char_indices().map(|(i, _)| i).chain([s.len()]).collect();
        for i in idx {
            let t = &s[..i];
            let _ = detect_format_info(t);
            let _ = read_str(t);
            let _ = detect_format_bytes(t.as_bytes());
        }
    }
}

#[test]
fn random_mutations_never_panic() {
    let mut rng = Rng(0x9E3779B97F4A7C15);
    let seeds = seeds();
    for round in 0..4000 {
        let mut b = seeds[round % seeds.len()].clone().into_bytes();
        b.truncate(2000);
        for _ in 0..1 + rng.below(6) {
            if b.is_empty() {
                break;
            }
            let i = rng.below(b.len());
            match rng.below(4) {
                0 => {
                    b.remove(i);
                }
                1 => b.insert(i, b"<>\"'=![]-?/ &x\xff"[rng.below(15)]),
                2 => b[i] = rng.next() as u8,
                _ => b.truncate(i),
            }
        }
        let s = String::from_utf8_lossy(&b).into_owned();
        let _ = detect_format_info(&s);
        let _ = read_str(&s);
        let _ = detect_format_bytes(&b);
    }
}
