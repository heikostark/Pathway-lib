use pathwaykit::*;

#[test]
fn a_fasta_must_not_match_other_organisms_or_compounds() {
    let mut p = Pathway::new("p", "p");
    p.add_entity(Entity::new("1", "hsa:10", EntityKind::Gene)).unwrap();
    p.add_entity(Entity::new("2", "mmu:10", EntityKind::Gene)).unwrap();
    let mut c = Entity::new("3", "cpd:10", EntityKind::Compound);
    c.xrefs.push(Xref::new("kegg.compound", "10"));
    p.add_entity(c).unwrap();
    let n = p.attach_fasta(&b">hsa:10\nACGT\n"[..]).unwrap();
    assert_eq!(n, 1);
    assert!(p.entity("1").unwrap().sequence.is_some());
    assert!(p.entity("2").unwrap().sequence.is_none(), "mmu:10 got hsa:10 sequence");
    assert!(p.entity("3").unwrap().sequence.is_none(), "compound got a sequence");
}

#[test]
fn b_merge_is_atomic() {
    let mut a = Pathway::new("a", "a");
    a.add_entity(Entity::new("X", "x", EntityKind::Compound)).unwrap();
    a.add_reaction(Reaction::new("R", false)).unwrap();
    let mut b = Pathway::new("b", "b");
    b.add_entity(Entity::new("N", "n", EntityKind::Compound)).unwrap();
    b.add_entity(Entity::new("R", "clash with reaction id of a", EntityKind::Compound)).unwrap();
    let before = a.clone();
    assert!(a.merge(&b).is_err());
    assert_eq!(a, before, "failed merge modified the pathway");
}

#[test]
fn c_gpml_group_referenced_by_graphid() {
    let xml = r#"<Pathway xmlns="http://pathvisio.org/GPML/2013a" Name="g">
 <DataNode TextLabel="A" GraphId="a" GroupRef="grp"><Graphics CenterX="1" CenterY="1" Width="1" Height="1"/><Xref Database="" ID=""/></DataNode>
 <DataNode TextLabel="M" GraphId="m" Type="Metabolite"><Graphics CenterX="1" CenterY="1" Width="1" Height="1"/><Xref Database="" ID=""/></DataNode>
 <Group GroupId="grp" GraphId="gg" Style="Group"/>
 <Interaction GraphId="i1"><Graphics><Point X="0" Y="0" GraphRef="gg"/><Point X="1" Y="1" GraphRef="m" ArrowHead="Arrow"/></Graphics><Xref Database="" ID=""/></Interaction>
</Pathway>"#;
    let p = read_str(xml).unwrap();
    assert_eq!(p.relations.len(), 1, "line to group (by GraphId) lost");
}

#[test]
fn d_biopax_full_uri_references_and_level2() {
    let xml = r##"<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#" xml:base="http://ex.org/">
 <bp:SmallMolecule rdf:ID="a"><bp:displayName>A</bp:displayName></bp:SmallMolecule>
 <bp:SmallMolecule rdf:about="http://ex.org/b"><bp:displayName>B</bp:displayName></bp:SmallMolecule>
 <bp:BiochemicalReaction rdf:ID="r"><bp:left rdf:resource="http://ex.org/a"/><bp:right rdf:resource="#b"/></bp:BiochemicalReaction>
</rdf:RDF>"##;
    let p = read_str(xml).unwrap();
    assert_eq!(p.reactions[0].reactants.len(), 1, "full-URI reference to rdf:ID not resolved");
    assert_eq!(p.reactions[0].products.len(), 1, "#id reference to rdf:about=base+id not resolved");

    let l2 = r#"<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bp="http://www.biopax.org/release/biopax-level2.owl#"><bp:pathway rdf:ID="p"/></rdf:RDF>"#;
    assert!(read_str(l2).is_err(), "BioPAX Level 2 must be rejected, not silently read as empty");
}

#[test]
fn e_sbml_id_collisions() {
    let mut p = Pathway::new("m", "m");
    p.add_entity(Entity::new("A", "A", EntityKind::Compound)).unwrap();
    p.parameters.insert("A".into(), 3.0);
    p.parameters.insert("bound_0".into(), 1.0);
    let mut r = Reaction::new("bound_0x", false);
    r.upper_bound = Some(5.0);
    p.add_reaction(r).unwrap();
    // two ids that sanitize to the same SId
    p.add_entity(Entity::new("x:1", "x", EntityKind::Compound)).unwrap();
    p.add_entity(Entity::new("x_1", "y", EntityKind::Compound)).unwrap();
    let xml = sbml::write_string(&p).unwrap();
    let root = xml::Element::parse(&xml).unwrap();
    let model = root.child("model").unwrap();
    let mut ids = std::collections::HashSet::new();
    for d in model.descendants() {
        if matches!(d.local_name(), "species" | "parameter" | "reaction" | "compartment") {
            let id = d.attr("id").unwrap().to_string();
            assert!(ids.insert(id.clone()), "duplicate SId {id}");
        }
    }
}

#[test]
fn f_deeply_nested_input_does_not_overflow_the_stack() {
    let depth = 200_000;
    let xml = format!("{}{}", "<a>".repeat(depth), "</a>".repeat(depth));
    let h = std::thread::Builder::new().stack_size(2 * 1024 * 1024).spawn(move || read_str(&xml).is_err()).unwrap();
    assert!(h.join().expect("stack overflow / panic"), "expected a depth error");
}

#[test]
fn g_gene_rules() {
    let mut p = Pathway::new("m", "m");
    for g in ["g1", "g2", "g3"] {
        p.add_entity(Entity::new(g, g, EntityKind::Gene)).unwrap();
    }
    for (rule, ok) in [("g1 AND g2", true), ("(g1 or g2) and g3", true), ("g1 and", false), ("(g1", false), ("g1 g2", false), ("", true)] {
        let mut q = p.clone();
        let mut r = Reaction::new("R", false);
        r.gene_rule = Some(rule.into());
        q.add_reaction(r).unwrap();
        assert_eq!(sbml::write_string(&q).is_ok(), ok, "rule {rule:?}");
    }
    // and/or precedence survives the roundtrip
    let mut q = p.clone();
    let mut r = Reaction::new("R", false);
    r.gene_rule = Some("g1 or g2 and g3".into());
    q.add_reaction(r).unwrap();
    let back = sbml::read_str(&sbml::write_string(&q).unwrap()).unwrap();
    let rule = back.reaction("R").unwrap().gene_rule.clone().unwrap();
    assert_eq!(edit::eval_rule(&rule, &|g| g == "g1"), Some(true));
    assert_eq!(edit::eval_rule(&rule, &|g| g == "g2"), Some(false));
    assert_eq!(edit::eval_rule(&rule, &|g| g == "g2" || g == "g3"), Some(true));
}

#[test]
fn h_special_characters_incl_newlines_and_unicode() {
    let mut p = Pathway::new("m", "Name\nwith\tnewline & <tag> \"q\" 'a' ü€");
    let mut e = Entity::new("x", "line1\nline2 ü", EntityKind::Compound);
    e.xrefs.push(Xref::new("db", "a&b<c>"));
    p.add_entity(e).unwrap();
    for f in [Format::Sbml, Format::BioPax, Format::Gpml, Format::Kgml, Format::CobraJson] {
        let q = read_str(&write_string(&p, f).unwrap()).unwrap();
        let e = &q.entities[0];
        assert_eq!(e.name, "line1\nline2 ü", "{f:?} entity name");
    }
}

#[test]
fn i_kgml_entry_without_reaction_gets_placeholder_and_reads_back() {
    let mut p = Pathway::new("m", "m");
    p.add_entity(Entity::new("A", "A", EntityKind::Compound)).unwrap();
    p.add_entity(Entity::new("B", "B", EntityKind::Compound)).unwrap();
    let mut r = Reaction::new("R", false);
    r.reactants.push(StoichRef::new("A", 2.0));
    r.products.push(StoichRef::new("B", 1.0));
    p.add_reaction(r).unwrap();
    let q = kgml::read_str(&kgml::write_string(&p).unwrap()).unwrap();
    assert_eq!(q.reactions.len(), 1);
    q.validate().unwrap();
}

#[test]
fn j_json_roundtrip_exact() {
    let mut p = Pathway::new("m", "m");
    p.add_compartment(Compartment { id: "c".into(), name: "cyt".into(), size: None }).unwrap();
    let mut e = Entity::new("A", "A", EntityKind::Compound);
    e.compartment = Some("c".into());
    e.formula = Some("H2O".into());
    p.add_entity(e).unwrap();
    p.add_entity(Entity::new("B", "B", EntityKind::Compound)).unwrap();
    let mut r = Reaction::new("R", false);
    r.reactants.push(StoichRef::new("A", 1.5));
    r.products.push(StoichRef::new("B", 1.0));
    r.lower_bound = Some(0.0);
    r.upper_bound = Some(7.0);
    r.objective = 1.0;
    p.add_reaction(r).unwrap();
    let q = cobra_json::read_str(&cobra_json::write_string(&p).unwrap()).unwrap();
    assert_eq!(q.reactions, p.reactions);
    assert_eq!(q.entity("A").unwrap().formula, p.entity("A").unwrap().formula);
}
