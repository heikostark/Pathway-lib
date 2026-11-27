use pathwaykit::{Format, detect_format, detect_format_info, kgml, read_file, read_str, write_string};

fn data(n: &str) -> String {
    format!("{}/tests/data/{n}", env!("CARGO_MANIFEST_DIR"))
}
fn text(n: &str) -> String {
    std::fs::read_to_string(data(n)).unwrap()
}

#[test]
fn real_kegg_files_use_the_doctype() {
    for n in ["hsa00010.xml", "ko00010.xml", "ec00010.xml", "rn00010.xml", "hsm00300.xml"] {
        let i = detect_format_info(&text(n)).unwrap();
        assert_eq!(i.format, Format::Kgml, "{n}");
        assert_eq!(i.evidence, "DOCTYPE", "{n}");
        assert_eq!(i.version.as_deref(), Some("0.7.1"), "{n}");
    }
}

#[test]
fn real_gpml_file_uses_the_namespace() {
    let i = detect_format_info(&text("WP543_ketone_bodies.gpml")).unwrap();
    assert_eq!(i.format, Format::Gpml);
    assert_eq!(i.evidence, "namespace");
    assert!(i.version.is_some());
}

#[test]
fn gpml_namespace_variants() {
    for ns in ["http://genmapp.org/GPML/2007", "http://genmapp.org/GPML/2008a", "http://pathvisio.org/GPML/2013a"] {
        let xml = format!(r#"<?xml version="1.0"?><Pathway xmlns="{ns}" Name="x"><Graphics BoardWidth="1" BoardHeight="1"/></Pathway>"#);
        let i = detect_format_info(&xml).unwrap();
        assert_eq!(i.format, Format::Gpml, "{ns}");
        assert_eq!(i.version.as_deref(), ns.rsplit('/').next());
    }
}

#[test]
fn bare_pathway_roots_are_not_enough() {
    // an unrelated document with a root called "Pathway" / "pathway"
    assert_eq!(detect_format(r#"<Pathway name="x"><step/></Pathway>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format(r#"<Pathway xmlns="http://example.org/other"/>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format(r#"<pathway foo="1"><x/></pathway>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format(r#"<pathway xmlns="http://example.org/p" name="a" org="b"/>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format(r#"<?xml version="1.0"?><!DOCTYPE pathway SYSTEM "http://example.org/x.dtd"><pathway/>"#).unwrap(), Format::Unknown);
    assert!(read_str(r#"<Pathway name="x"/>"#).is_err());
}

#[test]
fn kgml_without_doctype_falls_back_to_attributes() {
    let xml = r#"<pathway name="path:ko00010" org="ko" number="00010"><entry id="1" name="cpd:C00031" type="compound"/></pathway>"#;
    let i = detect_format_info(xml).unwrap();
    assert_eq!((i.format, i.evidence), (Format::Kgml, "root attributes"));
}

#[test]
fn header_with_comments_bom_and_internal_subset() {
    let xml = "\u{feff}\n<?xml version=\"1.0\"?>\n<!-- <pathway> not the root -->\n<!DOCTYPE pathway SYSTEM \"http://www.genome.jp/kegg/xml/KGML_v0.7.2_.dtd\" [ <!ENTITY x \"a>b\"> ]>\n<!-- Creation date: 2020 -->\n<pathway name=\"path:x\"/>";
    let i = detect_format_info(xml).unwrap();
    assert_eq!((i.format, i.version.as_deref()), (Format::Kgml, Some("0.7.2")));
}

#[test]
fn other_formats_still_detected() {
    let sbml = r#"<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1"><model id="m"/></sbml>"#;
    let i = detect_format_info(sbml).unwrap();
    assert_eq!((i.format, i.version.as_deref()), (Format::Sbml, Some("L3V1")));
    let bp = r#"<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#"/>"#;
    let i = detect_format_info(bp).unwrap();
    assert_eq!((i.format, i.version.as_deref()), (Format::BioPax, Some("level3")));
    // plain RDF is not BioPAX
    assert_eq!(detect_format(r#"<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"/>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format("{\"metabolites\":[]}").unwrap(), Format::CobraJson);
    assert_eq!(detect_format("<graphml/>").unwrap(), Format::GraphMl);
    assert!(read_str(r#"<pathway name="a" org="b"><x></pathway>"#).is_err());
    assert!(detect_format("").is_err());
}

#[test]
fn written_kgml_carries_the_doctype_and_roundtrips() {
    let p = read_file(data("hsa00010.xml")).unwrap();
    let out = write_string(&p, Format::Kgml).unwrap();
    assert!(out.contains(kgml::DOCTYPE));
    assert!(out.find("<!DOCTYPE").unwrap() < out.find("<pathway").unwrap());
    let i = detect_format_info(&out).unwrap();
    assert_eq!((i.format, i.evidence), (Format::Kgml, "DOCTYPE"));
    assert_eq!(read_str(&out).unwrap().reactions.len(), p.reactions.len());
    // GPML written by the library is recognised by its namespace
    let g = write_string(&p, Format::Gpml).unwrap();
    assert_eq!(detect_format_info(&g).unwrap().format, Format::Gpml);
}

#[test]
fn bytes_detection_gzip_and_mat() {
    use pathwaykit::{detect_format_bytes, detect_format_info_bytes, gzip_bytes};
    let raw = std::fs::read(data("e_coli_core.xml.gz")).unwrap();
    let i = detect_format_info_bytes(&raw).unwrap();
    assert_eq!((i.format, i.compressed), (Format::Sbml, true));
    assert_eq!(detect_format_bytes(&std::fs::read(data("e_coli_core.mat")).unwrap()).unwrap(), Format::Mat);
    assert_eq!(detect_format_bytes(&std::fs::read(data("e_coli_core.mat.gz")).unwrap()).unwrap(), Format::Mat);
    let kgml = std::fs::read(data("hsa00010.xml")).unwrap();
    let i = detect_format_info_bytes(&gzip_bytes(&kgml).unwrap()).unwrap();
    assert_eq!((i.format, i.evidence, i.compressed), (Format::Kgml, "DOCTYPE", true));
    assert!(!detect_format_info_bytes(&kgml).unwrap().compressed);
    // nested gzip and binary garbage are errors
    assert!(detect_format_bytes(&gzip_bytes(&gzip_bytes(b"{}").unwrap()).unwrap()).is_err());
    assert!(detect_format_bytes(&[0xff, 0xfe, 0x00]).is_err());
}

#[test]
fn gpml_without_namespace_needs_gpml_structure() {
    let ok = r#"<Pathway Name="old"><Graphics BoardWidth="1" BoardHeight="1"/><DataNode TextLabel="A" GraphId="a"/></Pathway>"#;
    let i = detect_format_info(ok).unwrap();
    assert_eq!((i.format, i.evidence), (Format::Gpml, "root structure"));
    assert!(!i.warnings.is_empty());
    // wrong: no GPML child elements, or an unrelated namespace
    assert_eq!(detect_format(r#"<Pathway Name="x"><item/></Pathway>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format(r#"<Pathway xmlns="http://e.org/" Name="x"><DataNode/></Pathway>"#).unwrap(), Format::Unknown);
}

#[test]
fn unsupported_versions_warn_and_fail_clearly() {
    let l1 = r#"<sbml xmlns="http://www.sbml.org/sbml/level1" level="1" version="2"><model name="m"/></sbml>"#;
    let i = detect_format_info(l1).unwrap();
    assert_eq!(i.format, Format::Sbml);
    assert!(i.warnings.iter().any(|w| w.contains("Level 1")));
    assert!(read_str(l1).unwrap_err().to_string().contains("Level 1"));
    let bp2 = r#"<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns="http://www.biopax.org/release/biopax-level2.owl#"/>"#;
    let i = detect_format_info(bp2).unwrap();
    assert_eq!((i.format, i.version.as_deref()), (Format::BioPax, Some("level2")));
    assert!(!i.warnings.is_empty());
    assert!(read_str(bp2).unwrap_err().to_string().contains("Level 3"));
    let g = r#"<Pathway xmlns="http://pathvisio.org/GPML/2021" Name="n"/>"#;
    assert!(!detect_format_info(g).unwrap().warnings.is_empty());
    // the supported versions give no warnings
    assert!(detect_format_info(&text("WP543_ketone_bodies.gpml")).unwrap().warnings.is_empty());
}

#[test]
fn unknown_error_names_the_reason() {
    let e = read_str(r#"<Pathway Name="x"><item/></Pathway>"#).unwrap_err().to_string();
    assert!(e.contains("without GPML namespace"), "{e}");
}

#[test]
fn metatool_detection_is_line_based() {
    use pathwaykit::metatool;
    assert!(metatool::looks_like("-enzrev\nA B\n-cat\n R : A = B\n"));
    assert!(!metatool::looks_like("some text mentioning -CAT and -METINT inline\n"));
    assert!(!metatool::looks_like("-CAT\nonly one section\n"));
}

#[test]
fn review_fixes_sbml_namespace_and_kgml_children() {
    // foreign namespace on <sbml> is not SBML; no namespace at all still is
    assert_eq!(detect_format(r#"<sbml xmlns="http://e.org/x" level="3"/>"#).unwrap(), Format::Unknown);
    assert_eq!(detect_format(r#"<sbml level="2" version="4"><model/></sbml>"#).unwrap(), Format::Sbml);
    // header-less KGML with only name + entry children
    let xml = r#"<pathway name="p"><entry id="1" name="cpd:C1" type="compound"/></pathway>"#;
    assert_eq!(detect_format(xml).unwrap(), Format::Kgml);
    assert_eq!(detect_format(r#"<pathway name="p" title="t"/>"#).unwrap(), Format::Unknown);
}
