//! Real KEGG KGML files (different organisms / pathway types).
use pathwaykit::*;

fn load(name: &str) -> Pathway {
    read_file(format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

#[test]
fn real_kgml_files_roundtrip_and_convert() {
    // (file, entities, reactions, relations)
    let expect = [
        ("hsm00300.xml", 78, 11, 17),
        ("ctc03020.xml", 49, 0, 0),
        ("ko05219.xml", 34, 0, 15),
        ("ec00980.xml", 118, 36, 37),
        ("ko00563.xml", 52, 25, 49),
        ("rn00965.xml", 62, 0, 16),
    ];
    for (f, e, r, rel) in expect {
        let p = load(f);
        p.validate().unwrap();
        assert_eq!((p.entities.len(), p.reactions.len(), p.relations.len()), (e, r, rel), "{f}");
        let k = kgml::read_str(&kgml::write_string(&p).unwrap()).unwrap();
        assert_eq!((k.entities.len(), k.reactions.len(), k.relations.len()), (e, r, rel), "{f} kgml");
        for fmt in [Format::Sbml, Format::BioPax, Format::CobraJson] {
            let q = read_str(&write_string(&p, fmt).unwrap()).unwrap();
            assert_eq!(q.entities.len(), e, "{f} {fmt:?}");
            assert_eq!(q.reactions.len(), r, "{f} {fmt:?}");
            q.validate().unwrap();
        }
    }
}

#[test]
fn real_kgml_details() {
    let p = load("ko05219.xml");
    let g = p.entity("36").unwrap();
    assert_eq!(g.kind, EntityKind::Group);
    assert_eq!(g.components, vec!["23", "25"]);
    assert!(p.relations.iter().any(|r| r.subtypes.iter().any(|(n, v)| n == "phosphorylation" && v == "+p")));

    // duplicated reaction names (several enzyme entries share R05916) get unique ids
    let p = load("ko00563.xml");
    assert_eq!(p.reactions.iter().filter(|r| r.name == "rn:R05916").count(), 8);
    let ids: std::collections::HashSet<_> = p.reactions.iter().map(|r| &r.id).collect();
    assert_eq!(ids.len(), p.reactions.len());
    assert_eq!(p.entity("16").unwrap().xrefs[0], Xref::new("kegg.glycan", "G13045"));

    // `reaction`-type entries and reactions without substrates/products are tolerated
    let p = load("rn00965.xml");
    assert_eq!(p.entity("2").unwrap().extra["kgml_type"], "reaction");

    // multi-gene entries
    let p = load("hsm00300.xml");
    assert_eq!(p.entity("54").unwrap().xrefs.len(), 2);
    let r = p.reaction("rn:R01773 rn:R01775").unwrap();
    assert!(r.reversible);
}
