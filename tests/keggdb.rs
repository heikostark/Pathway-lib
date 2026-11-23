use pathwaykit::{Entity, EntityKind, Format, KeggDb, KeggKind, Pathway, Reaction, ResolveOptions, StoichRef, convert, read_file, read_str, write_string};

fn path(n: &str) -> String {
    format!("{}/tests/data/{n}", env!("CARGO_MANIFEST_DIR"))
}

fn db() -> KeggDb {
    KeggDb::from_files(&["kegg_compound.txt", "kegg_glycan.txt", "kegg_reaction.txt", "kegg_enzyme.txt"].map(path)).unwrap()
}

// ───────────── reading the four additional KGML files ─────────────

#[test]
fn glycolysis_maps_of_all_four_kinds_load() {
    // (file, entries, reaction elements, relations, kind of the reaction carriers)
    let cases = [("ec00010.xml", 94, 56, 214), ("hsa00010.xml", 95, 34, 84), ("ko00010.xml", 95, 57, 217), ("rn00010.xml", 95, 57, 217)];
    for (f, ents, rxns, rels) in cases {
        let p = read_file(path(f)).unwrap_or_else(|e| panic!("{f}: {e}"));
        assert_eq!((p.entities.len(), p.reactions.len(), p.relations.len()), (ents, rxns, rels), "{f}");
        p.validate().unwrap();
        assert_eq!(p.source, Format::Kgml);
        assert_eq!(p.title.as_deref(), Some("Glycolysis / Gluconeogenesis"), "{f}");
        assert_eq!(p.meta.created.as_deref(), Some("Feb 4, 2011 15:59:45 +0900 (GMT+09:00)"), "{f}");
        assert_eq!(p.entities.iter().filter(|e| e.kind == EntityKind::Compound).count(), 31, "{f}");
        // every format keeps all entities and reactions
        for fmt in [Format::Kgml, Format::Sbml, Format::BioPax, Format::CobraJson, Format::Gpml] {
            let q = read_str(&write_string(&p, fmt).unwrap()).unwrap();
            assert_eq!(q.reactions.len(), p.reactions.len(), "{f} {fmt:?}");
            assert!(q.entities.len() >= p.entities.iter().filter(|e| e.kind == EntityKind::Compound).count(), "{f} {fmt:?}");
        }
    }
    let hsa = read_file(path("hsa00010.xml")).unwrap();
    assert_eq!(hsa.organism.as_deref(), Some("hsa"));
    assert_eq!(hsa.entities.iter().filter(|e| e.extra.get("kgml_type").map(String::as_str) == Some("ortholog")).count(), 23);
    assert_eq!(hsa.entities.iter().filter(|e| e.kind == EntityKind::Gene).count(), 34 + 23);
    // R00431/R00726 share one enzyme entry; R01600 is catalysed by two entries and becomes two reactions
    assert!(hsa.reaction("113").is_some() || hsa.reactions.iter().any(|r| r.name.contains("R00431")));
    assert!(hsa.reactions.iter().filter(|r| r.name == "rn:R01600").count() == 2);
}

// ───────────── flat-file parser ─────────────

#[test]
fn flat_files_are_parsed() {
    let d = db();
    assert_eq!(d.count(&KeggKind::Compound), 39);
    assert_eq!(d.count(&KeggKind::Glycan), 7);
    assert_eq!(d.count(&KeggKind::Reaction), 21);
    assert_eq!(d.count(&KeggKind::Enzyme), 8);
    assert_eq!(d.len(), 75);

    let c = d.get("cpd:C00033").unwrap();
    assert_eq!(c.names, ["Acetate", "Acetic acid", "Ethanoic acid"]);
    assert_eq!((c.formula().as_deref(), c.exact_mass(), c.mol_weight()), (Some("C2H4O2"), Some(60.0211), Some(60.052)));
    assert!(c.dblinks().iter().any(|(db, _)| db == "CAS"));
    assert_eq!(d.get("C00033"), d.get("cpd:C00033"));

    let g = d.get("G00143").unwrap();
    assert_eq!((g.kind.clone(), g.mol_weight()), (KeggKind::Glycan, Some(203.2)));
    assert_eq!(g.text("COMPOSITION").as_deref(), Some("(GlcNAc)1 (Ino-P)1"));

    let r = d.get("rn:R00710").unwrap();
    assert_eq!(r.equation().as_deref(), Some("C00084 + C00003 + C00001 <=> C00033 + C00004 + C00080"));
    assert_eq!(r.enzymes(), ["1.2.1.3", "1.2.1.5"]);
    assert_eq!(r.name().as_deref(), Some("Acetaldehyde:NAD+ oxidoreductase"));

    let e = d.get("ec:1.2.1.3").unwrap();
    assert_eq!(d.get("EC 1.2.1.3"), Some(e));
    assert_eq!(e.kind, KeggKind::Enzyme);
    assert_eq!(e.names[0], "aldehyde dehydrogenase (NAD+)");
    assert!(e.names.len() > 3);
    assert!(d.get("C99999").is_none());
}

#[test]
fn parser_is_tolerant() {
    let mut d = KeggDb::new();
    assert_eq!(d.parse("").unwrap(), 0);
    assert_eq!(d.parse("no entries here\nFOO bar\n").unwrap(), 0);
    // CRLF line ends, no closing ///, wrapped DBLINKS
    let n = d.parse("ENTRY       C00001                      Compound\r\nNAME        H2O;\r\n            Water\r\nDBLINKS     CAS: 7732-18-5\r\n            ChEBI: 15377\r\n").unwrap();
    assert_eq!(n, 1);
    let c = d.get("C00001").unwrap();
    assert_eq!(c.names, ["H2O", "Water"]);
    assert_eq!(c.dblinks(), [("CAS".to_string(), vec!["7732-18-5".to_string()]), ("ChEBI".to_string(), vec!["15377".to_string()])]);
    // an entry without name or formula
    d.parse("ENTRY       R99999                      Reaction\nDEFINITION  A + B <=> C\n///\n").unwrap();
    assert_eq!(d.get("R99999").unwrap().name().as_deref(), Some("A + B <=> C"));
    // random bytes never panic
    let mut x = 7u64;
    let junk: String = (0..5000).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1); (b' ' + (x >> 58) as u8) as char }).collect();
    let _ = d.parse(&junk);
    // gzip files are accepted
    let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut z, std::fs::read(path("kegg_glycan.txt")).unwrap().as_slice()).unwrap();
    let tmp = std::env::temp_dir().join("pathwaykit_glycan_test.gz");
    std::fs::write(&tmp, z.finish().unwrap()).unwrap();
    assert_eq!(KeggDb::new().load_file(&tmp).unwrap(), 7);
    let _ = std::fs::remove_file(tmp);
}

// ───────────── name resolution ─────────────

#[test]
fn names_are_resolved_for_compounds_reactions_enzymes_and_maps() {
    let d = db();
    let mut p = read_file(path("hsa00010.xml")).unwrap();
    let before: Vec<String> = p.entities.iter().map(|e| e.name.clone()).collect();
    let rep = p.resolve_kegg_names(&d, &ResolveOptions::default());

    let c = p.entities.iter().find(|e| e.name == "cpd:C00033").unwrap();
    assert_eq!(c.display_name.as_deref(), Some("Acetate"));
    assert_eq!(c.synonyms, ["Acetic acid", "Ethanoic acid"]);
    assert_eq!((c.formula.as_deref(), c.mass), (Some("C2H4O2"), Some(60.052)));
    assert_eq!(c.extra["kegg_exact_mass"], "60.0211");
    assert!(c.xrefs.iter().any(|x| x.db == "kegg.compound" && x.id == "C00033"));
    assert!(c.xrefs.iter().any(|x| x.db == "cas"));
    assert!(c.xrefs.iter().any(|x| x.db == "chebi" && x.id.starts_with("CHEBI:")));

    // genes: first symbol of the map label, maps: title
    assert_eq!(p.entity("13").unwrap().display_name.as_deref(), Some("ALDOA"));
    assert_eq!(p.entity("41").unwrap().display_name.as_deref(), Some("Pentose phosphate pathway"));
    assert_eq!(p.entity("75").unwrap().display_name.as_deref(), Some("Glycolysis / Gluconeogenesis"));
    // orthologs only have an id as label: no invented name
    assert_eq!(p.entity("38").unwrap().display_name, None);

    // reactions
    let r = p.reactions.iter().find(|r| r.name == "rn:R00710").unwrap();
    assert_eq!(r.display_name.as_deref(), Some("Acetaldehyde:NAD+ oxidoreductase"));
    assert_eq!(r.extra["equation"], "C00084 + C00003 + C00001 <=> C00033 + C00004 + C00080");
    assert_eq!(r.extra["definition"], "Acetaldehyde + NAD+ + H2O <=> Acetate + NADH + H+");
    assert!(r.xrefs.iter().any(|x| x.db == "ec-code" && x.id == "1.2.1.3"));
    // reaction without NAME: the definition serves as name
    let mut ec = read_file(path("ec00010.xml")).unwrap();
    ec.resolve_kegg_names(&d, &ResolveOptions::default());
    let r = ec.reactions.iter().find(|r| r.name == "rn:R00755").unwrap();
    assert!(r.display_name.as_deref().unwrap().contains("Thiamin diphosphate"));

    // identifiers are never touched
    assert_eq!(before, p.entities.iter().map(|e| e.name.clone()).collect::<Vec<_>>());
    assert_eq!(p.reactions.iter().find(|r| r.display_name.is_some()).map(|r| r.name.starts_with("rn:")), Some(true));

    // report: 31 compounds, 10 of them not in the (partial) database
    assert_eq!(rep.entities, 21);
    assert_eq!(rep.unresolved_entities, ["92", "97", "100", "103", "104", "105", "106", "107", "108", "109"]);
    assert_eq!(rep.reactions, 10);
    assert_eq!(rep.unresolved_reactions.len(), 24);
    assert!(rep.labeled_from_graphics > 30);

    // nothing is lost when writing KGML again
    let q = read_str(&write_string(&p, Format::Kgml).unwrap()).unwrap();
    assert_eq!(q.entities.iter().map(|e| e.name.clone()).collect::<Vec<_>>(), before);
    assert_eq!(q.reactions.len(), p.reactions.len());
}

#[test]
fn enzymes_and_glycans() {
    let d = db();
    let mut p = read_file(path("ec00010.xml")).unwrap();
    p.resolve_kegg_names(&d, &ResolveOptions::default());
    let e = p.entities.iter().find(|e| e.name == "ec:1.2.1.3").unwrap();
    assert_eq!(e.display_name.as_deref(), Some("aldehyde dehydrogenase (NAD+)"));
    assert!(e.synonyms.contains(&"NAD-aldehyde dehydrogenase".to_string()));
    assert!(e.extra.contains_key("sysname") && e.extra.contains_key("class"));

    let mut g = read_file(path("ko00563.xml")).unwrap();
    let rep = g.resolve_kegg_names(&d, &ResolveOptions::default());
    assert_eq!(rep.entities, 11);
    let gl = g.entities.iter().find(|e| e.name.starts_with("gl:") && e.extra.contains_key("composition")).expect("a resolved glycan");
    assert!(gl.mass.is_some() && gl.extra["composition"].contains("GlcN"), "{gl:?}");
    // nameless glycans are shown by their composition
    assert_eq!(gl.display_name.as_deref(), Some(gl.extra["composition"].as_str()));
    // glycans that are not in the database stay unnamed, and are reported
    assert!(rep.unresolved_entities.contains(&"16".to_string()));
    assert_eq!(g.entity("16").unwrap().display_name, None);
}

#[test]
fn options_and_idempotence() {
    let d = db();
    let mut p = read_file(path("hsa00010.xml")).unwrap();
    p.entity_mut("40").unwrap().display_name = Some("mein Acetat".into());
    p.entity_mut("40").unwrap().formula = Some("X".into());
    let r1 = p.resolve_kegg_names(&d, &ResolveOptions::default());
    assert_eq!(p.entity("40").unwrap().display_name.as_deref(), Some("mein Acetat"));
    assert_eq!(p.entity("40").unwrap().formula.as_deref(), Some("X"));
    let snapshot = p.clone();
    let r2 = p.resolve_kegg_names(&d, &ResolveOptions::default());
    assert_eq!(snapshot, p, "second run changes nothing");
    assert_eq!((r1.entities, r1.reactions), (r2.entities, r2.reactions));
    p.resolve_kegg_names(&d, &ResolveOptions { overwrite: true, ..Default::default() });
    assert_eq!(p.entity("40").unwrap().display_name.as_deref(), Some("Acetate"));
    assert_eq!(p.entity("40").unwrap().formula.as_deref(), Some("C2H4O2"));
    // minimal run: names only
    let mut q = read_file(path("hsa00010.xml")).unwrap();
    q.resolve_kegg_names(&d, &ResolveOptions { add_details: false, labels_from_graphics: false, apply_stoichiometry: false, overwrite: false });
    assert!(q.entity("40").unwrap().formula.is_none() && q.entity("13").unwrap().display_name.is_none());
    assert_eq!(q.entity("40").unwrap().display_name.as_deref(), Some("Acetate"));
    // an empty database resolves nothing but does not fail
    let mut z = read_file(path("hsa00010.xml")).unwrap();
    let rep = z.resolve_kegg_names(&KeggDb::new(), &ResolveOptions::default());
    assert_eq!((rep.entities, rep.reactions), (0, 0));
}

#[test]
fn stoichiometry_from_equations() {
    let mut d = KeggDb::new();
    d.parse(
        "ENTRY       R00004                      Reaction\nNAME        diphosphate phosphohydrolase\nEQUATION    C00013 + C00001 <=> 2 C00009\n///\n\
         ENTRY       R77777                      Reaction\nNAME        polymer\nEQUATION    C00404 + n C00001 <=> (n+1) C02174\n///\n\
         ENTRY       R88888                      Reaction\nNAME        mixed\nEQUATION    3 C00001 + C00002 <=> C00008 + 2 C00009 + 0.5 C00010\n///\n",
    )
    .unwrap();
    let mut p = Pathway::new("t", "t");
    for (id, n) in [("1", "cpd:C00013"), ("2", "cpd:C00001"), ("3", "cpd:C00009"), ("4", "cpd:C00404"), ("5", "cpd:C02174"), ("6", "cpd:C00002"), ("7", "cpd:C00008"), ("8", "cpd:C00010")] {
        p.entities.push(Entity::new(id, n, EntityKind::Compound));
    }
    let mk = |id: &str, name: &str, l: &[&str], r: &[&str]| {
        let mut x = Reaction::new(id, false);
        x.name = name.into();
        x.reactants = l.iter().map(|e| StoichRef::new(*e, 1.0)).collect();
        x.products = r.iter().map(|e| StoichRef::new(*e, 1.0)).collect();
        x
    };
    p.reactions.push(mk("a", "rn:R00004", &["1", "2"], &["3"]));
    p.reactions.push(mk("b", "rn:R77777", &["4", "2"], &["5"]));
    // KGML may draw the reaction in the opposite direction of the equation
    p.reactions.push(mk("c", "rn:R88888", &["7", "3", "8"], &["2", "6"]));
    // two ids in one reaction: no coefficients are applied
    p.reactions.push(mk("d", "rn:R00004 rn:R88888", &["1"], &["3"]));
    let rep = p.resolve_kegg_names(&d, &ResolveOptions::default());
    let c = |r: &str, e: &str| {
        let r = p.reaction(r).unwrap();
        r.reactants.iter().chain(&r.products).find(|s| s.entity == e).unwrap().stoichiometry
    };
    assert_eq!(c("a", "3"), 2.0);
    assert_eq!((c("b", "4"), c("b", "2"), c("b", "5")), (1.0, 1.0, 1.0)); // n, (n+1) stay 1
    assert_eq!((c("c", "2"), c("c", "6"), c("c", "7"), c("c", "3"), c("c", "8")), (3.0, 1.0, 1.0, 2.0, 0.5));
    assert_eq!(c("d", "3"), 1.0);
    assert_eq!(rep.stoichiometry_updated, 4);
    // the model is now balanced in terms of the equation: S has the real coefficients
    let s = pathwaykit::stoich::StoichMatrix::from_pathway(&p);
    assert!(s.to_dense().iter().any(|v| (v.abs() - 2.0).abs() < 1e-12));
    // switched off
    let mut q = Pathway::new("t", "t");
    q.entities = p.entities.clone();
    q.reactions.push(mk("a", "rn:R00004", &["1", "2"], &["3"]));
    q.resolve_kegg_names(&d, &ResolveOptions { apply_stoichiometry: false, ..Default::default() });
    assert_eq!(q.reaction("a").unwrap().products[0].stoichiometry, 1.0);
}

#[test]
fn works_for_models_with_kegg_xrefs() {
    // BiGG / COBRA models carry KEGG ids as cross-references instead of in the name
    let mut p = Pathway::new("m", "m");
    let mut e = Entity::new("ac_c", "ac_c", EntityKind::Compound);
    e.xrefs.push(pathwaykit::Xref::new("kegg.compound", "C00033"));
    p.entities.push(e);
    let rep = p.resolve_kegg_names(&db(), &ResolveOptions::default());
    assert_eq!(rep.entities, 1);
    assert_eq!(p.entity("ac_c").unwrap().display_name.as_deref(), Some("Acetate"));
    assert_eq!(p.entity("ac_c").unwrap().name, "ac_c");
}

#[test]
fn display_names_reach_the_output_formats() {
    let d = db();
    let mut p = read_file(path("hsa00010.xml")).unwrap();
    p.resolve_kegg_names(&d, &ResolveOptions::default());
    let sbml = write_string(&p, Format::Sbml).unwrap();
    assert!(sbml.contains("name=\"Acetate\"") && sbml.contains("Acetaldehyde:NAD+ oxidoreductase"));
    let back = read_str(&sbml).unwrap();
    assert!(back.entities.iter().any(|e| e.name == "Acetate" && e.formula.is_none() || e.name == "Acetate"));
    assert!(write_string(&p, Format::BioPax).unwrap().contains("<bp:displayName"));
    assert!(write_string(&p, Format::CobraJson).unwrap().contains("\"name\": \"Acetate\""));
    let g = write_string(&p, Format::Gml).unwrap();
    assert!(g.contains("name \"Acetate\"") && g.contains("synonyms \"Acetic acid;Ethanoic acid\""));
    assert!(write_string(&p, Format::GraphMl).unwrap().contains(">Acetate<"));
    // KGML keeps the identifiers
    assert!(write_string(&p, Format::Kgml).unwrap().contains("name=\"cpd:C00033\""));
    // JSON of the model keeps the new fields; older JSON without them still loads
    let j = p.to_json().unwrap();
    assert_eq!(Pathway::from_json(&j).unwrap(), p);
    let old = j.replace("\"display_name\"", "\"display_name_x\"").replace("\"synonyms\"", "\"synonyms_x\"");
    assert!(Pathway::from_json(&old).is_ok());
    let _ = convert;
}
