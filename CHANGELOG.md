# Changelog

## 0.8.2

* **Format detection reworked** (new module `detect`): KGML is recognized by its `DOCTYPE`
  (`www.genome.jp/kegg/xml/KGML_v….dtd`), GPML by its namespace (`genmapp.org/GPML/…`,
  `pathvisio.org/GPML/…`), BioPAX and SBML by their namespaces. A bare root `pathway` / `Pathway`
  no longer counts; such documents (and plain RDF) are now `Format::Unknown`.
  Header-less KGML is still accepted if the root has no namespace and carries `name` plus `org`/`number`.
* New `detect_format_info` / `FormatInfo`: header version (KGML `0.7.1`, GPML `2013a`, SBML `L3V1`, BioPAX `level3`) and evidence.
* `kgml::write_string` now writes the KGML `DOCTYPE` (`kgml::DOCTYPE`) like KEGG's own files.
* Behaviour change: GPML without any structure of GPML and without namespace is no longer auto-detected.
* `detect_format_bytes` / `detect_format_info_bytes`: detection for raw bytes incl. gzip and MAT; `FormatInfo` has `compressed` and `warnings`.
* GPML without namespace is detected again if it has a `Name` attribute and GPML child elements (evidence `root structure`).
* Warnings (and clear `read_str` errors) for SBML Level 1 and BioPAX Level 1/2; warning for GPML newer than 2013a.
* The error for unrecognised documents names the reason.
* `metatool::looks_like` is line based and allocation free (before: the whole text was upper-cased).
* Tests: `tests/detect.rs`, `tests/detect_fuzz.rs` (all header prefixes and 4000 random mutations without panic),
  `tests/data_present.rs` (clear message if test data is missing, see `tests/data/README.md`),
  `tests/docs_links.rs` (relative links and anchors resolve, EN/DE documentation have the same structure);
  test data files restored in `tests/data`.
* Review fixes: `<sbml>` with a foreign namespace is `Unknown`; header-less KGML is also accepted with `entry`/`relation`/`reaction` children; ambiguous intra-doc link in `metatool` (`cargo doc -D warnings` is clean).
* Fixed a README link that pointed to a heading of the German documentation.

## 0.8.0

* New format `Format::Metatool` (read and write) and module `metatool`.
* New modules: `efm` (elementary flux modes), `layout`, `routing`, `geom`, `palette`, `style`,
  `keggset`, `genes`; new helpers `gzip_bytes` and `gunzip_text`.
* `Format` has a new variant `Metatool` (match statements over `Format` need a new arm).
* Added in the first place for the Pathway Studio GUI, which now uses them instead of its own copies.
