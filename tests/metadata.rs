use pathwaykit::{Comment, Format, Pathway, Xref, convert, read_file, read_str, write_string};

fn data(name: &str) -> Pathway {
    read_file(format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

fn sample() -> Pathway {
    let mut p = Pathway::new("m1", "Mein Modell");
    p.title = Some("Titel".into());
    p.organism = Some("Mus musculus".into());
    let m = &mut p.meta;
    m.description = Some("Zeile eins\nZeile zwei".into());
    m.version = Some("7".into());
    m.created = Some("2011-03-25T17:54:42+09:00".into());
    m.last_modified = Some("2012-05-16".into());
    m.authors = vec!["Ada Lovelace".into(), "Grace Hopper".into()];
    m.email = Some("ada@example.org".into());
    m.license = Some("CC BY 4.0".into());
    m.data_source = Some("WikiPathways".into());
    m.xrefs = vec![Xref::new("taxonomy", "10090"), Xref::new("kegg.pathway", "mmu00010")];
    m.comments = vec![Comment { source: "note".into(), text: "Hinweis".into() }];
    p
}

#[test]
fn kgml_header() {
    let p = data("ctc03020.xml");
    assert_eq!(p.organism.as_deref(), Some("ctc"));
    assert_eq!(p.title.as_deref(), Some("RNA polymerase"));
    assert_eq!(p.meta.created.as_deref(), Some("Mar 25, 2011 17:54:42 +0900 (GMT+09:00)"));
    assert!(p.meta.link.as_deref().unwrap().contains("ctc03020"));
    assert!(p.meta.image.as_deref().unwrap().ends_with(".png"));
    let back = read_str(&write_string(&p, Format::Kgml).unwrap()).unwrap();
    assert_eq!(back.meta.created, p.meta.created);
    assert_eq!(back.meta.link, p.meta.link);
    assert_eq!(back.meta.image, p.meta.image);
}

#[test]
fn gpml_metadata() {
    let p = data("WP543_ketone_bodies.gpml");
    assert_eq!(p.meta.license.as_deref(), Some("CC BY 2.0"));
    assert_eq!(p.meta.last_modified.as_deref(), Some("5/16/2012"));
    assert_eq!(p.organism.as_deref(), Some("Mus musculus"));
    assert!(p.meta.description.as_deref().unwrap().starts_with("Ketone bodies"));
    assert!(p.meta.comments.iter().any(|c| c.source == "GenMAPP notes" && c.text.contains("Ketogenesis")));
    let back = read_str(&write_string(&p, Format::Gpml).unwrap()).unwrap();
    assert_eq!(back.meta.license, p.meta.license);
    assert_eq!(back.meta.last_modified, p.meta.last_modified);
    assert_eq!(back.meta.description, p.meta.description);
    assert_eq!(back.meta.comments, p.meta.comments);
}

#[test]
fn sbml_roundtrip() {
    let p = sample();
    let back = read_str(&write_string(&p, Format::Sbml).unwrap()).unwrap();
    assert_eq!(back.meta.description, p.meta.description);
    assert_eq!(back.meta.created, p.meta.created);
    assert_eq!(back.meta.last_modified, p.meta.last_modified);
    assert_eq!(back.meta.authors, p.meta.authors);
    assert_eq!(back.meta.email, p.meta.email);
    assert_eq!(back.meta.xrefs, p.meta.xrefs);
    assert!(back.validate().is_ok());
}

#[test]
fn sbml_dates_are_normalised() {
    let mut p = sample();
    p.meta.created = Some("Mar 25, 2011 17:54:42 +0900 (GMT+09:00)".into());
    p.meta.last_modified = Some("5/16/2012".into());
    let back = read_str(&write_string(&p, Format::Sbml).unwrap()).unwrap();
    assert_eq!(back.meta.created.as_deref(), Some("2011-03-25T17:54:42+09:00"));
    assert_eq!(back.meta.last_modified.as_deref(), Some("2012-05-16"));
}

#[test]
fn biopax_roundtrip() {
    let p = sample();
    let back = read_str(&write_string(&p, Format::BioPax).unwrap()).unwrap();
    assert_eq!(back.name, "Mein Modell");
    assert_eq!(back.title, p.title);
    assert_eq!(back.organism, p.organism);
    assert_eq!(back.meta.license, p.meta.license);
    assert_eq!(back.meta.data_source, p.meta.data_source);
    assert!(back.meta.xrefs.contains(&Xref::new("kegg.pathway", "mmu00010")));
    let texts: Vec<_> = back.meta.comments.iter().map(|c| c.text.as_str()).collect();
    assert!(texts.contains(&"Hinweis") && texts.contains(&"Zeile eins\nZeile zwei"));
}

#[test]
fn cobra_roundtrip() {
    let p = sample();
    let back = read_str(&write_string(&p, Format::CobraJson).unwrap()).unwrap();
    assert_eq!(back.meta.version.as_deref(), Some("7"));
    assert_eq!(back.meta.description, p.meta.description);
    assert_eq!(back.meta.comments, p.meta.comments);
    assert_eq!(back.meta.xrefs.len(), 2);
}

#[test]
fn gpml_roundtrip_all_fields() {
    let p = sample();
    let back = read_str(&write_string(&p, Format::Gpml).unwrap()).unwrap();
    assert_eq!(back.meta.version, p.meta.version);
    assert_eq!(back.meta.authors, p.meta.authors);
    assert_eq!(back.meta.maintainer, p.meta.maintainer);
    assert_eq!(back.meta.data_source, p.meta.data_source);
    assert_eq!(back.meta.email, p.meta.email);
    assert_eq!(back.meta.license, p.meta.license);
}

#[test]
fn json_and_edit_keep_metadata() {
    let p = sample();
    assert_eq!(Pathway::from_json(&p.to_json().unwrap()).unwrap().meta, p.meta);
    // JSON written before `meta` existed still loads
    let mut v: serde_json::Value = serde_json::from_str(&p.to_json().unwrap()).unwrap();
    v.as_object_mut().unwrap().remove("meta");
    assert_eq!(Pathway::from_json(&v.to_string()).unwrap().meta, Default::default());
    assert_eq!(p.subpathway(&[]).unwrap().meta, p.meta);
    let _ = convert;
}
