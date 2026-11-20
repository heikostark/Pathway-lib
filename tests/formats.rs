use pathwaykit::*;

const KGML: &str = r##"<?xml version="1.0"?>
<pathway name="path:ko00010" org="ko" number="00010" title="Glycolysis" image="x.png" link="http://k">
  <entry id="1" name="cpd:C00031" type="compound" link="http://c">
    <graphics name="Glc" fgcolor="#000000" bgcolor="#FFFFFF" type="circle" x="10" y="20" width="8" height="8"/>
  </entry>
  <entry id="2" name="cpd:C00668" type="compound"/>
  <entry id="3" name="cpd:C00002" type="compound"/>
  <entry id="4" name="ec:2.7.1.1" type="enzyme"/>
  <entry id="5" name="ko:K00844 ko:K12407" type="ortholog"/>
  <relation entry1="4" entry2="5" type="PPrel"><subtype name="activation" value="--&gt;"/></relation>
  <reaction id="4" name="rn:R01786" type="irreversible">
    <substrate id="1" name="cpd:C00031"/><substrate id="3" name="cpd:C00002"/>
    <product id="2" name="cpd:C00668"/>
  </reaction>
</pathway>"##;

#[test]
fn kgml_read() {
    let p = kgml::read_str(KGML).unwrap();
    assert_eq!(p.title.as_deref(), Some("Glycolysis"));
    assert_eq!(p.entities.len(), 5);
    assert_eq!(p.entity("5").unwrap().extra["kgml_type"], "ortholog");
    assert_eq!(p.entity("5").unwrap().xrefs.len(), 2);
    assert_eq!(p.entity("1").unwrap().graphics.as_ref().unwrap().x, 10.0);
    let r = &p.reactions[0];
    assert_eq!(r.id, "rn:R01786");
    assert_eq!(r.reactants.len(), 2);
    assert_eq!(r.modifiers, vec!["4"]);
    assert!(!r.reversible);
    assert_eq!(p.relations[0].subtypes[0], ("activation".into(), "-->".into()));
    p.validate().unwrap();
}

#[test]
fn kgml_roundtrip() {
    let p = kgml::read_str(KGML).unwrap();
    let out = kgml::write_string(&p).unwrap();
    let q = kgml::read_str(&out).unwrap();
    assert_eq!(p.entities, q.entities);
    assert_eq!(p.reactions, q.reactions);
    assert_eq!(p.relations, q.relations);
    assert_eq!(p.title, q.title);
}

#[test]
fn kgml_to_sbml_to_biopax() {
    let p = kgml::read_str(KGML).unwrap();
    let sbml_xml = sbml::write_string(&p).unwrap();
    let s = sbml::read_str(&sbml_xml).unwrap();
    assert_eq!(s.reactions.len(), 1);
    assert_eq!(s.reactions[0].reactants.len(), 2);
    assert_eq!(s.entity("_1").unwrap().xrefs[0], Xref::new("kegg.compound", "C00031"));
    let bp_xml = biopax::write_string(&s).unwrap();
    let b = biopax::read_str(&bp_xml).unwrap();
    assert_eq!(b.reactions.len(), 1);
    assert_eq!(b.reactions[0].reactants.len(), 2);
    assert_eq!(b.reactions[0].products.len(), 1);
    b.validate().unwrap();
}

#[test]
fn sbml_fbc_roundtrip() {
    let mut p = Pathway::new("m", "Toy");
    p.add_compartment(Compartment { id: "c".into(), name: "cytosol".into(), size: Some(1.0) }).unwrap();
    for id in ["A", "B"] {
        let mut e = Entity::new(id, id, EntityKind::Compound);
        e.compartment = Some("c".into());
        e.charge = Some(-1);
        e.xrefs.push(Xref::new("chebi", "CHEBI:1"));
        p.add_entity(e).unwrap();
    }
    p.add_entity(Entity::new("g1", "gene 1", EntityKind::Gene)).unwrap();
    p.add_entity(Entity::new("g2", "gene 2", EntityKind::Gene)).unwrap();
    let mut r = Reaction::new("R1", true);
    r.reactants.push(StoichRef::new("A", 2.0));
    r.products.push(StoichRef::new("B", 1.0));
    r.lower_bound = Some(-5.0);
    r.upper_bound = Some(10.0);
    r.objective = 1.0;
    r.gene_rule = Some("g1 and (g2 or g1)".into());
    p.add_reaction(r).unwrap();
    let xml = sbml::write_string(&p).unwrap();
    let q = sbml::read_str(&xml).unwrap();
    let r = q.reaction("R1").unwrap();
    assert_eq!(r.reactants[0].stoichiometry, 2.0);
    assert_eq!((r.lower_bound, r.upper_bound), (Some(-5.0), Some(10.0)));
    assert_eq!(r.objective, 1.0);
    assert_eq!(r.gene_rule.as_deref(), Some("g1 and (g2 or g1)"));
    assert!(r.reversible);
    assert_eq!(q.entity("A").unwrap().charge, Some(-1));
    assert_eq!(q.entity("A").unwrap().xrefs, vec![Xref::new("chebi", "CHEBI:1")]);
    assert_eq!(q.entity("g1").unwrap().kind, EntityKind::Gene);
    assert!(q.parameters.is_empty(), "bound parameters must be folded into the reactions");
    q.validate().unwrap();
}

#[test]
fn sbml_level2_cobra_bounds() {
    let xml = r#"<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
 <model id="m"><listOfCompartments><compartment id="c"/></listOfCompartments>
 <listOfSpecies><species id="A" compartment="c" boundaryCondition="true"/><species id="B" compartment="c"/></listOfSpecies>
 <listOfReactions><reaction id="R" reversible="false">
   <listOfReactants><speciesReference species="A"/></listOfReactants>
   <listOfProducts><speciesReference species="B" stoichiometry="3"/></listOfProducts>
   <kineticLaw><listOfParameters>
     <parameter id="LOWER_BOUND" value="1"/><parameter id="UPPER_BOUND" value="7"/>
     <parameter id="OBJECTIVE_COEFFICIENT" value="1"/></listOfParameters></kineticLaw>
 </reaction></listOfReactions></model></sbml>"#;
    let p = read_str(xml).unwrap();
    let r = &p.reactions[0];
    assert_eq!((r.lower_bound, r.upper_bound, r.objective), (Some(1.0), Some(7.0), 1.0));
    assert_eq!(r.products[0].stoichiometry, 3.0);
    assert!(p.entity("A").unwrap().boundary);
}

const BIOPAX: &str = r##"<?xml version="1.0"?>
<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#" xml:base="http://x/">
 <bp:Pathway rdf:ID="P1"><bp:displayName>Demo</bp:displayName>
   <bp:pathwayComponent rdf:resource="#R1"/></bp:Pathway>
 <bp:CellularLocationVocabulary rdf:ID="cyt"><bp:term>cytosol</bp:term></bp:CellularLocationVocabulary>
 <bp:UnificationXref rdf:ID="x1"><bp:db>ChEBI</bp:db><bp:id>CHEBI:17234</bp:id></bp:UnificationXref>
 <bp:SmallMoleculeReference rdf:ID="ref1"><bp:chemicalFormula>C6H12O6</bp:chemicalFormula>
   <bp:molecularWeight>180.16</bp:molecularWeight><bp:xref rdf:resource="#x1"/></bp:SmallMoleculeReference>
 <bp:SmallMolecule rdf:ID="glc"><bp:displayName>glucose</bp:displayName>
   <bp:entityReference rdf:resource="#ref1"/><bp:cellularLocation rdf:resource="#cyt"/></bp:SmallMolecule>
 <bp:SmallMolecule rdf:ID="g6p"><bp:displayName>G6P</bp:displayName></bp:SmallMolecule>
 <bp:Protein rdf:ID="hk"><bp:displayName>Hexokinase</bp:displayName></bp:Protein>
 <bp:BiochemicalReaction rdf:ID="R1"><bp:displayName>HK</bp:displayName>
   <bp:left rdf:resource="#glc"/><bp:right rdf:resource="#g6p"/>
   <bp:conversionDirection>LEFT-TO-RIGHT</bp:conversionDirection>
   <bp:participantStoichiometry><bp:Stoichiometry rdf:ID="s1"><bp:physicalEntity rdf:resource="#glc"/>
     <bp:stoichiometricCoefficient>2</bp:stoichiometricCoefficient></bp:Stoichiometry></bp:participantStoichiometry>
 </bp:BiochemicalReaction>
 <bp:Catalysis rdf:ID="cat1"><bp:controller rdf:resource="#hk"/><bp:controlled rdf:resource="#R1"/></bp:Catalysis>
</rdf:RDF>"##;

#[test]
fn biopax_read_and_roundtrip() {
    let p = biopax::read_str(BIOPAX).unwrap();
    assert_eq!(p.name, "Demo");
    assert_eq!(p.entities.len(), 3);
    let glc = p.entity("glc").unwrap();
    assert_eq!(glc.formula.as_deref(), Some("C6H12O6"));
    assert_eq!(glc.xrefs, vec![Xref::new("chebi", "CHEBI:17234")]);
    assert_eq!(glc.compartment.as_deref(), Some("cyt"));
    assert_eq!(p.compartment("cyt").unwrap().name, "cytosol");
    let r = &p.reactions[0];
    assert_eq!(r.reactants[0].stoichiometry, 2.0);
    assert_eq!(r.modifiers, vec!["hk"]);
    p.validate().unwrap();

    let out = biopax::write_string(&p).unwrap();
    let q = biopax::read_str(&out).unwrap();
    assert_eq!(q.entities.len(), 3);
    assert_eq!(q.reactions[0].reactants, p.reactions[0].reactants);
    assert_eq!(q.reactions[0].modifiers, vec!["hk"]);
    assert_eq!(q.entity("glc").unwrap().formula, glc.formula);
    assert_eq!(q.entity("glc").unwrap().xrefs, glc.xrefs);
}

#[test]
fn autodetect_and_json() {
    assert_eq!(detect_format(KGML).unwrap(), Format::Kgml);
    assert_eq!(detect_format(BIOPAX).unwrap(), Format::BioPax);
    let p = read_str(KGML).unwrap();
    let j = p.to_json().unwrap();
    assert_eq!(Pathway::from_json(&j).unwrap(), p);
    assert!(read_str("<foo/>").is_err());
    assert!(read_str("<pathway><entry").is_err());
}

#[test]
fn special_characters_survive() {
    let mut p = Pathway::new("m", "A & B <test> \"q\"");
    let mut e = Entity::new("x", "5'-P & <co>", EntityKind::Compound);
    e.compartment = None;
    p.add_entity(e).unwrap();
    for f in [Format::Sbml, Format::BioPax, Format::Kgml] {
        let q = read_str(&write_string(&p, f).unwrap()).unwrap();
        assert!(q.entities.iter().any(|e| e.name == "5'-P & <co>"), "{f:?}");
    }
}
