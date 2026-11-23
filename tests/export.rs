use pathwaykit::{Compartment, Entity, EntityKind, Format, GraphKind, GraphOptions, Pathway, Reaction, Relation, StoichRef, convert, detect_format, gml, graphml, read_file, read_str, write_string};
use pathwaykit::xml::Element;

fn path(n: &str) -> String {
    format!("{}/tests/data/{n}", env!("CARGO_MANIFEST_DIR"))
}

fn toy() -> Pathway {
    let mut p = Pathway::new("t", "Spielzeug \"Netz\" & Ärger\nzweite Zeile");
    p.organism = Some("Mus musculus".into());
    p.meta.last_modified = Some("2012-05-16".into());
    p.meta.license = Some("CC BY 4.0".into());
    p.add_compartment(Compartment { id: "c".into(), name: "cytosol".into(), size: None }).unwrap();
    for (id, name) in [("A", "Äpfel & <Birnen>"), ("B", "B \"quoted\""), ("C", "C"), ("ATP", "ATP")] {
        let mut e = Entity::new(id, name, EntityKind::Compound);
        e.compartment = Some("c".into());
        e.charge = Some(-2);
        p.add_entity(e).unwrap();
    }
    p.add_entity(Entity::new("g1", "gene", EntityKind::Gene)).unwrap();
    for (id, a, b) in [("R1", "A", "B"), ("R2", "A", "B"), ("R3", "B", "C")] {
        let mut r = Reaction::new(id, id == "R3");
        r.reactants.push(StoichRef::new(a, 2.0));
        r.reactants.push(StoichRef::new("ATP", 1.0));
        r.products.push(StoichRef::new(b, 1.5));
        r.modifiers.push("g1".into());
        r.lower_bound = Some(0.0);
        r.upper_bound = Some(1e-7);
        r.gene_rule = Some("g1".into());
        p.add_reaction(r).unwrap();
    }
    p.set_objective("R3").unwrap();
    p.relations.push(Relation { from: "g1".into(), to: "A".into(), kind: "GErel".into(), subtypes: vec![("expression".into(), "-->".into())] });
    p
}

fn graphml_parts(s: &str) -> (Vec<Element>, Vec<Element>, Element) {
    let root = Element::parse(s).unwrap();
    assert_eq!(root.local_name(), "graphml");
    let g = root.child("graph").unwrap().clone();
    let nodes = g.children_named("node").cloned().collect();
    let edges = g.children_named("edge").cloned().collect();
    (nodes, edges, root)
}

#[test]
fn graphml_bipartite() {
    let p = toy();
    let s = graphml::write_string(&p).unwrap();
    let (nodes, edges, root) = graphml_parts(&s);
    assert_eq!(nodes.len(), 5 + 3); // 4 compounds + gene + 3 reactions
    // 3 reactions × (2 substrates + 1 product + 1 modifier) + 1 relation
    assert_eq!(edges.len(), 3 * 4 + 1);
    let ids: std::collections::HashSet<_> = nodes.iter().map(|n| n.attr("id").unwrap().to_string()).collect();
    for e in &edges {
        assert!(ids.contains(e.attr("source").unwrap()) && ids.contains(e.attr("target").unwrap()));
    }
    // every <data> refers to a declared <key>
    let keys: std::collections::HashSet<_> = root.children_named("key").map(|k| k.attr("id").unwrap().to_string()).collect();
    for d in root.descendants().into_iter().filter(|d| d.local_name() == "data") {
        assert!(keys.contains(d.attr("key").unwrap()));
    }
    // typed keys
    let ty = |name: &str| root.children_named("key").find(|k| k.attr("attr.name") == Some(name)).unwrap().attr("attr.type").unwrap().to_string();
    assert_eq!((ty("charge").as_str(), ty("reversible").as_str(), ty("upperBound").as_str(), ty("stoichiometry").as_str(), ty("name").as_str()), ("long", "boolean", "double", "double", "string"));
    // special characters survive the XML round trip
    let a = nodes.iter().find(|n| n.attr("id") == Some("A")).unwrap();
    assert!(a.children_named("data").any(|d| d.text() == "Äpfel & <Birnen>"));
    // graph level information
    let g = root.child("graph").unwrap();
    assert!(g.children_named("data").any(|d| d.text() == "2012-05-16"));
    assert_eq!(g.attr("edgedefault"), Some("directed"));
}

#[test]
fn species_graph_and_ignore() {
    let p = toy();
    let o = GraphOptions { kind: GraphKind::Species, ignore: vec!["ATP".into(), "g1".into()], relations: false };
    let (nodes, edges, _) = graphml_parts(&graphml::write_string_with(&p, &o).unwrap());
    assert_eq!(nodes.len(), 3);
    assert_eq!(edges.len(), 3); // A→B via R1 and R2, B→C via R3
    let g = gml::write_string_with(&p, &o).unwrap();
    assert!(g.contains("multigraph 1")); // R1 and R2 are parallel
    assert!(!gml::write_string_with(&p, &GraphOptions { kind: GraphKind::Species, ignore: vec!["ATP".into(), "g1".into(), "A".into()], relations: false }).unwrap().contains("multigraph"));
}

#[test]
fn gml_syntax() {
    let p = toy();
    let s = gml::write_string(&p).unwrap();
    assert!(s.starts_with("Creator \"pathwaykit"));
    assert_eq!(s.matches('[').count(), s.matches(']').count() - 0);
    assert_eq!(s.matches("\n  node [").count(), 8);
    assert_eq!(s.matches("\n  edge [").count(), 13);
    // 7-bit clean, escaped quotes / ampersands / non-ASCII / newlines
    assert!(s.is_ascii());
    assert!(s.contains("Spielzeug &quot;Netz&quot; &amp; &#196;rger&#10;zweite Zeile"));
    // reals always carry a decimal point, booleans are 0/1
    assert!(s.contains("upperBound 1.0e-7") || s.contains("upperBound 1.0e-07"), "{}", s.lines().find(|l| l.contains("upperBound")).unwrap());
    assert!(s.contains("stoichiometry 2.0") && s.contains("reversible 1") && s.contains("reversible 0"));
    // node ids are consecutive integers, the pathway id is the label
    assert!(s.contains("node [\n    id 0\n    label \"A\"") && s.contains("label \"R3\""));
}

#[test]
fn layout_is_exported_as_graphics_block() {
    let p = read_file(path("ctc03020.xml")).unwrap();
    let s = gml::write_string(&p).unwrap();
    assert!(s.contains("graphics [\n      x 113.0\n      y 59.0\n      w 146.0\n      h 27.0\n    ]"));
    let (nodes, _, _) = graphml_parts(&graphml::write_string(&p).unwrap());
    assert_eq!(nodes.len(), p.entities.len() + p.reactions.len());
}

#[test]
fn relations_become_edges() {
    let p = read_file(path("ec00980.xml")).unwrap();
    assert!(!p.relations.is_empty());
    let with = graphml_parts(&graphml::write_string(&p).unwrap()).1.len();
    let without = graphml_parts(&graphml::write_string_with(&p, &GraphOptions { relations: false, ..Default::default() }).unwrap()).1.len();
    assert_eq!(with - without, p.relations.len());
}

#[test]
fn integration_with_format_api() {
    let p = toy();
    for f in [Format::GraphMl, Format::Gml] {
        let s = write_string(&p, f).unwrap();
        assert_eq!(detect_format(&s).unwrap(), f);
        assert!(read_str(&s).is_err(), "{f:?} cannot be read");
    }
    let sbml = write_string(&p, Format::Sbml).unwrap();
    assert!(convert(&sbml, Format::Gml).unwrap().contains("graph ["));
    // XML and JSON detection are unaffected
    assert_eq!(detect_format(&sbml).unwrap(), Format::Sbml);
}

#[test]
fn works_for_large_models() {
    let p = read_file(path("e_coli_core.json.gz")).unwrap();
    let (nodes, edges, _) = graphml_parts(&graphml::write_string(&p).unwrap());
    assert_eq!(nodes.len(), 209 + 95);
    assert_eq!(edges.len(), p.reactions.iter().map(|r| r.reactants.len() + r.products.len() + r.modifiers.len()).sum::<usize>());
}
