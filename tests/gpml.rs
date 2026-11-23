use pathwaykit::*;

fn load() -> Pathway {
    read_file(format!("{}/tests/data/WP543_ketone_bodies.gpml", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

#[test]
fn wikipathways_file_is_interpreted() {
    let p = load();
    assert_eq!(p.source, Format::Gpml);
    assert_eq!(p.name, "Synthesis and Degradation of Ketone Bodies");
    assert_eq!(p.organism.as_deref(), Some("Mus musculus"));
    assert_eq!(p.meta.license.as_deref(), Some("CC BY 2.0"));
    p.validate().unwrap();

    // 5 gene products + 6 metabolites + 5 labels that lines refer to
    let genes = p.entities.iter().filter(|e| e.kind == EntityKind::Gene).count();
    let mets = p.entities.iter().filter(|e| e.kind == EntityKind::Compound).count();
    assert_eq!((genes, mets), (5, 6));
    assert_eq!(p.entity("bcd").unwrap().xrefs, vec![Xref::new("ncbigene", "110446")]);
    assert_eq!(p.entity("d87a2").unwrap().xrefs, vec![Xref::new("pubchem.compound", "441")]);
    // pre-2010 coordinates are divided by 15
    let g = p.entity("bcd").unwrap().graphics.as_ref().unwrap();
    assert!((g.x - 10290.0 / 15.0).abs() < 1e-9);

    // metabolite-to-metabolite lines are reactions
    assert_eq!(p.reactions.len(), 5);
    let acetoacetate_bhb = p.reactions.iter().find(|r| r.reactants[0].entity == "da020" && r.products[0].entity == "d87a2").unwrap();
    assert!(acetoacetate_bhb.reversible);
    assert_eq!(acetoacetate_bhb.modifiers, vec!["fb6"]); // Bdh1

    // HMG-CoA synthase: acetoacetyl-CoA + acetyl-CoA (branch line on the anchor) -> HMG-CoA, catalysed by Hmgcs2
    let hmgcs = p.reactions.iter().find(|r| r.products.iter().any(|s| s.entity == "eb9") && r.reactants.iter().any(|s| s.entity == "c2a")).unwrap();
    let mut subs: Vec<_> = hmgcs.reactants.iter().map(|s| s.entity.as_str()).collect();
    subs.sort();
    assert_eq!(subs, vec!["c2a", "f67"]);
    assert_eq!(hmgcs.modifiers, vec!["dd3"]);

    // HMG-CoA lyase: HMG-CoA -> acetyl-CoA + acetoacetate (second product via anchor)
    let hmgcl = p.reactions.iter().find(|r| r.reactants[0].entity == "eb9" && r.products[0].entity == "b5d").unwrap();
    assert_eq!(hmgcl.products.len(), 2);
    assert_eq!(hmgcl.modifiers, vec!["b54"]);

    // links to other pathways become relations to Map entities
    assert!(p.relations.iter().any(|r| r.from == "f99" && r.to == "c2a"));
    assert_eq!(p.entity("f99").unwrap().kind, EntityKind::Map);
    assert!(p.meta.description.as_deref().unwrap().starts_with("Ketone bodies are"));
}

#[test]
fn gpml_roundtrip_and_conversions() {
    let p = load();
    let xml = gpml::write_string(&p).unwrap();
    assert!(xml.contains("http://pathvisio.org/GPML/2013a"));
    let q = read_str(&xml).unwrap();
    q.validate().unwrap();
    assert_eq!(q.entities.len(), p.entities.len());
    assert_eq!(q.reactions.len(), p.reactions.len());
    assert_eq!(q.relations.len(), p.relations.len());
    for (a, b) in p.reactions.iter().zip(&q.reactions) {
        let sets = |r: &Reaction| {
            let mut v: Vec<String> = r.reactants.iter().map(|s| format!("-{}", s.entity)).chain(r.products.iter().map(|s| format!("+{}", s.entity))).chain(r.modifiers.iter().map(|m| format!("m{m}"))).collect();
            v.sort();
            v
        };
        assert_eq!(sets(a), sets(b));
        assert_eq!(a.reversible, b.reversible);
    }
    assert_eq!(q.entity("bcd").unwrap().xrefs, p.entity("bcd").unwrap().xrefs);

    // all other formats
    for f in [Format::Kgml, Format::Sbml, Format::BioPax, Format::CobraJson] {
        let r = read_str(&write_string(&p, f).unwrap()).unwrap();
        assert_eq!(r.reactions.len(), p.reactions.len(), "{f:?}");
    }
    // and from KGML to GPML
    let k = read_file(format!("{}/tests/data/hsm00300.xml", env!("CARGO_MANIFEST_DIR"))).unwrap();
    let g = read_str(&write_string(&k, Format::Gpml).unwrap()).unwrap();
    assert_eq!(g.entities.len(), k.entities.len());
    assert_eq!(g.reactions.len(), k.reactions.len());
}

#[test]
fn gpml_group_and_detection() {
    let xml = r#"<Pathway xmlns="http://pathvisio.org/GPML/2013a" Name="g">
 <Graphics BoardWidth="500" BoardHeight="500"/>
 <DataNode TextLabel="A" GraphId="a" GroupRef="grp" Type="Protein"><Graphics CenterX="10" CenterY="10" Width="40" Height="20"/><Xref Database="Ensembl" ID="ENSG1"/></DataNode>
 <DataNode TextLabel="B" GraphId="b" GroupRef="grp" Type="Protein"><Graphics CenterX="60" CenterY="10" Width="40" Height="20"/><Xref Database="" ID=""/></DataNode>
 <Group GroupId="grp" GraphId="gg" Style="Complex"/>
 <InfoBox CenterX="0" CenterY="0"/></Pathway>"#;
    assert_eq!(detect_format(xml).unwrap(), Format::Gpml);
    let p = read_str(xml).unwrap();
    let g = p.entity("gg").unwrap();
    assert_eq!(g.kind, EntityKind::Complex);
    assert_eq!(g.components, vec!["a", "b"]);
    assert_eq!(p.entity("a").unwrap().xrefs[0], Xref::new("ensembl", "ENSG1"));
    assert!(p.entity("b").unwrap().xrefs.is_empty());
    let q = read_str(&write_string(&p, Format::Gpml).unwrap()).unwrap();
    assert_eq!(q.entity("gg").unwrap().components.len(), 2);
}
