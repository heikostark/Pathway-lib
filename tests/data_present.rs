//! Fails with a clear message when `tests/data` is incomplete (e.g. missing from a source archive).
const REQUIRED: &[&str] = &[
    "WP543_ketone_bodies.gpml", "ctc03020.xml", "e_coli_core.json.gz", "e_coli_core.mat", "e_coli_core.mat.gz",
    "e_coli_core.xml.gz", "ec00010.xml", "ec00980.xml", "hsa00010.xml", "hsm00300.xml", "kegg_compound.txt",
    "kegg_enzyme.txt", "kegg_glycan.txt", "kegg_reaction.txt", "ko00010.xml", "ko00563.xml", "ko05219.xml",
    "metatool_example.dat", "rn00010.xml", "rn00965.xml",
];

#[test]
fn test_data_is_complete() {
    let dir = format!("{}/tests/data", env!("CARGO_MANIFEST_DIR"));
    let missing: Vec<_> = REQUIRED.iter().filter(|f| !std::path::Path::new(&format!("{dir}/{f}")).is_file()).collect();
    assert!(missing.is_empty(), "missing test data in {dir}: {missing:?} (see tests/data/README.md)");
}
