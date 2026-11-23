//! e_coli_core in all supported containers: JSON, SBML, MAT, plain and gzip-compressed.
use flate2::{Compression, read::GzDecoder, write::{GzEncoder, ZlibEncoder}};
use pathwaykit::{EntityKind, Format, Pathway, fba::{FbaOptions, fba}, read_bytes, read_file, read_str, write_string};
use std::io::{Read, Write};

fn path(n: &str) -> String {
    format!("{}/tests/data/{n}", env!("CARGO_MANIFEST_DIR"))
}
fn gunzip(n: &str) -> Vec<u8> {
    let mut v = Vec::new();
    GzDecoder::new(std::fs::File::open(path(n)).unwrap()).read_to_end(&mut v).unwrap();
    v
}
fn bare(id: &str) -> &str {
    ["M_", "R_", "G_"].iter().find_map(|p| id.strip_prefix(p)).unwrap_or(id)
}
const FILES: [(&str, Format); 4] = [
    ("e_coli_core.json.gz", Format::CobraJson),
    ("e_coli_core.xml.gz", Format::Sbml),
    ("e_coli_core.mat.gz", Format::Mat),
    ("e_coli_core.mat", Format::Mat),
];

#[test]
fn all_containers_load() {
    for (f, fmt) in FILES {
        let p = read_file(path(f)).unwrap_or_else(|e| panic!("{f}: {e}"));
        assert_eq!(p.source, fmt, "{f}");
        assert_eq!(p.id, "e_coli_core", "{f}");
        assert_eq!(p.reactions.len(), 95, "{f}");
        assert_eq!(p.entities.iter().filter(|e| e.kind == EntityKind::Compound).count(), 72, "{f}");
        assert_eq!(p.entities.iter().filter(|e| e.kind == EntityKind::Gene).count(), 137, "{f}");
        assert_eq!(p.compartments.len(), 2, "{f}");
        p.validate().unwrap();
        let o = fba(&p, &FbaOptions::default()).unwrap();
        assert!((o.objective - 0.873922).abs() < 1e-5, "{f}: {}", o.objective);
    }
}

fn assert_same(a: &Pathway, b: &Pathway, with_gene_names: bool) {
    let norm = |r: &Option<String>| {
        r.clone().unwrap_or_default().replace(['(', ')'], "").split_whitespace().filter(|t| *t != "and" && *t != "or").map(|t| bare(t).to_string()).collect::<std::collections::BTreeSet<_>>()
    };
    for ra in &a.reactions {
        let rb = b.reaction(&ra.id).or_else(|| b.reaction(&format!("R_{}", ra.id))).unwrap_or_else(|| panic!("{} missing", ra.id));
        let side = |v: &[pathwaykit::StoichRef]| {
            let mut x: Vec<_> = v.iter().map(|s| (bare(&s.entity).to_string(), s.stoichiometry)).collect();
            x.sort_by(|p, q| p.0.cmp(&q.0));
            x
        };
        assert_eq!(side(&ra.reactants), side(&rb.reactants), "{}", ra.id);
        assert_eq!(side(&ra.products), side(&rb.products), "{}", ra.id);
        assert_eq!(ra.bounds(1000.0), rb.bounds(1000.0), "{}", ra.id);
        assert_eq!(ra.objective, rb.objective, "{}", ra.id);
        assert_eq!(norm(&ra.gene_rule), norm(&rb.gene_rule), "{}", ra.id);
        assert_eq!(ra.name, rb.name);
    }
    for ea in a.entities.iter().filter(|e| e.kind == EntityKind::Compound) {
        let eb = b.entity(&ea.id).or_else(|| b.entity(&format!("M_{}", ea.id))).unwrap();
        assert_eq!((&ea.formula, ea.charge, &ea.name, &ea.compartment), (&eb.formula, eb.charge, &eb.name, &eb.compartment), "{}", ea.id);
    }
    if with_gene_names {
        for ea in a.entities.iter().filter(|e| e.kind == EntityKind::Gene) {
            assert!(b.entity(&ea.id).or_else(|| b.entity(&format!("G_{}", ea.id))).is_some(), "{}", ea.id);
        }
    }
}

#[test]
fn json_sbml_and_mat_describe_the_same_model() {
    let j = read_file(path("e_coli_core.json.gz")).unwrap();
    assert_same(&j, &read_file(path("e_coli_core.xml.gz")).unwrap(), true);
    assert_same(&j, &read_file(path("e_coli_core.mat")).unwrap(), true);
}

#[test]
fn gzip_and_plain_agree_and_bytes_api_works() {
    let plain = gunzip("e_coli_core.mat.gz");
    assert_eq!(plain, std::fs::read(path("e_coli_core.mat")).unwrap());
    assert_eq!(read_bytes(&plain).unwrap(), read_file(path("e_coli_core.mat.gz")).unwrap());
    let xml = String::from_utf8(gunzip("e_coli_core.xml.gz")).unwrap();
    assert_eq!(read_str(&xml).unwrap(), read_bytes(xml.as_bytes()).unwrap());
    // a UTF-8 byte order mark is ignored
    assert_eq!(read_bytes(format!("\u{feff}{xml}").as_bytes()).unwrap().reactions.len(), 95);
    // gzip written by us
    let mut z = GzEncoder::new(Vec::new(), Compression::default());
    z.write_all(xml.as_bytes()).unwrap();
    assert_eq!(read_bytes(&z.finish().unwrap()).unwrap().reactions.len(), 95);
    // gzip inside gzip is refused
    let mut z = GzEncoder::new(Vec::new(), Compression::default());
    z.write_all(&std::fs::read(path("e_coli_core.json.gz")).unwrap()).unwrap();
    assert!(read_bytes(&z.finish().unwrap()).is_err());
}

#[test]
fn mat_with_compressed_elements() {
    let raw = std::fs::read(path("e_coli_core.mat")).unwrap();
    let (head, body) = raw.split_at(128);
    let mut z = ZlibEncoder::new(Vec::new(), Compression::default());
    z.write_all(body).unwrap();
    let z = z.finish().unwrap();
    // one miCOMPRESSED element wrapping all variables
    let mut out = head.to_vec();
    out.extend_from_slice(&15u32.to_le_bytes());
    out.extend_from_slice(&(z.len() as u32).to_le_bytes());
    out.extend_from_slice(&z);
    let p = read_bytes(&out).unwrap();
    assert_eq!((p.reactions.len(), p.entities.len()), (95, 209));
}

#[test]
fn mat_errors_are_reported_not_panicked() {
    let raw = std::fs::read(path("e_coli_core.mat")).unwrap();
    // truncated anywhere
    for cut in (0..raw.len()).step_by(997) {
        let _ = read_bytes(&raw[..cut]);
    }
    // corrupted bytes (deterministic pseudo random)
    let mut x = 12345u64;
    for _ in 0..300 {
        let mut b = raw.clone();
        for _ in 0..8 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let i = 128 + (x >> 33) as usize % (b.len() - 128);
            b[i] = (x >> 20) as u8;
        }
        let _ = read_bytes(&b);
    }
    let mut v73 = raw.clone();
    v73[..10].copy_from_slice(b"MATLAB 7.3");
    assert!(read_bytes(&v73).unwrap_err().to_string().contains("7.3"));
    assert!(read_bytes(b"MATLAB 5.0 MAT-file").is_err());
    let mut bad_order = raw.clone();
    bad_order[126] = b'X';
    assert!(read_bytes(&bad_order).is_err());
}

#[test]
fn mat_cannot_be_written_or_read_as_text() {
    let p = read_file(path("e_coli_core.mat")).unwrap();
    assert!(write_string(&p, Format::Mat).is_err());
    assert!(read_str("MATLAB 5.0").is_err());
}

#[test]
fn conversion_from_mat_roundtrips() {
    let p = read_file(path("e_coli_core.mat")).unwrap();
    for f in [Format::Sbml, Format::CobraJson, Format::BioPax] {
        let q = read_str(&write_string(&p, f).unwrap()).unwrap();
        assert_eq!(q.reactions.len(), 95, "{f:?}");
        if f != Format::BioPax {
            // BioPAX has no flux bounds or objective
            let o = fba(&q, &FbaOptions::default()).unwrap();
            assert!((o.objective - 0.873922).abs() < 1e-5, "{f:?}");
        }
    }
}
