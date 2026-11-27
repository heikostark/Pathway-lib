//! # pathwaykit
//!
//! Read, write, convert, edit and analyse biological pathways in
//! [KGML](https://www.genome.jp/kegg/xml/docs/), [SBML](https://sbml.org/) (with FBC) and
//! [BioPAX](https://www.biopax.org/) Level 3.
//!
//! * [`model`]   – common [`Pathway`] model (serde/JSON capable)
//! * [`kgml`], [`sbml`], [`biopax`], [`gpml`], [`cobra_json`] – format readers and writers
//! * [`edit`]    – consistent editing operations (`impl Pathway`)
//! * [`graph`]   – `petgraph` views, paths, components, network expansion
//! * [`stoich`]  – sparse stoichiometric matrix (`sprs`) and null spaces (`nalgebra`)
//! * [`fba`]     – flux balance / variability analysis, knock-outs (`good_lp`)
//! * [`metatool`], [`efm`] – Metatool files and elementary flux modes
//! * [`layout`], [`routing`], [`geom`], [`palette`], [`style`], [`keggset`], [`genes`] – layout, line routing, colours, element styles, KEGG map sets and gene helpers (no GUI dependency)
//! * [`seq`]     – FASTA sequences (`rust-bio`) and SDF-derived formulas (`bio_files`)
//!
//! ```
//! use pathwaykit::{Format, read_str, write_string};
//! let kgml = r#"<pathway name="path:demo" org="ko" number="1">
//!   <entry id="1" name="cpd:C00001" type="compound"/>
//!   <entry id="2" name="cpd:C00002" type="compound"/>
//!   <entry id="3" name="ec:1.1.1.1" type="enzyme"/>
//!   <reaction id="3" name="rn:R00001" type="reversible">
//!     <substrate id="1" name="cpd:C00001"/><product id="2" name="cpd:C00002"/>
//!   </reaction></pathway>"#;
//! let p = read_str(kgml).unwrap();
//! let sbml = write_string(&p, Format::Sbml).unwrap();
//! assert!(sbml.contains("<reaction"));
//! ```

pub mod biopax;
pub mod cobra_json;
pub mod detect;
pub mod edit;
pub mod error;
pub mod efm;
pub mod export;
pub mod fba;
pub mod genes;
pub mod geom;
pub mod gml;
pub mod gpml;
pub mod graphml;
pub mod graph;
pub mod keggdb;
pub mod keggset;
pub mod kgml;
pub mod layout;
pub mod mat;
pub mod metatool;
pub mod model;
pub mod palette;
pub mod sbml;
pub mod routing;
pub mod seq;
pub mod stoich;
pub mod style;
pub mod xml;

pub use detect::FormatInfo;
pub use error::{Error, Result};
pub use export::{GraphKind, GraphOptions};
pub use keggdb::{KeggDb, KeggEntry, KeggKind, ResolveOptions, ResolveReport};
pub use model::*;

use std::path::Path;

/// Guess the format of a document from its header.
///
/// * `{` → COBRA JSON; Metatool and GML by their keywords.
/// * XML: the prolog and the root start tag are inspected, not only the root name:
///   KGML needs the `DOCTYPE` with `www.genome.jp/kegg/xml/KGML…` (fallback: attributes `name` +
///   `org`/`number`, no namespace), GPML the namespace `genmapp.org/GPML/…` or
///   `pathvisio.org/GPML/…` (fallback: no namespace, `Name` attribute and GPML child elements),
///   BioPAX a `biopax.org/release/biopax-level…` namespace, SBML the `sbml.org/sbml/level…`
///   namespace (or just the root `sbml`), GraphML the root `graphml`.
///
/// Other XML documents (also with a root `pathway` / `Pathway`) give [`Format::Unknown`].
/// See [`detect_format_info`] for the version, warnings and the evidence, and
/// [`detect_format_bytes`] for gzip / MAT input.
pub fn detect_format(xml: &str) -> Result<Format> {
    detect_format_info(xml).map(|i| i.format)
}

/// Like [`detect_format`], additionally returning the header version (KGML `0.7.1`, GPML `2013a`, …),
/// warnings about unsupported versions and what the decision was based on.
pub fn detect_format_info(xml: &str) -> Result<detect::FormatInfo> {
    let head = xml.trim_start_matches('\u{feff}').trim_start();
    let plain = |format| detect::FormatInfo { format, evidence: "content", ..Default::default() };
    if head.starts_with('{') {
        return Ok(plain(Format::CobraJson));
    }
    if head.starts_with('<') {
        return match detect::scan_head(head) {
            Some(h) => Ok(detect::classify(&h)),
            // malformed prolog: let the XML parser report the error
            None => {
                xml::Element::parse(head)?;
                Ok(plain(Format::Unknown))
            }
        };
    }
    if metatool::looks_like(xml) {
        return Ok(plain(Format::Metatool));
    }
    if head.starts_with("Creator") || head.strip_prefix("graph").is_some_and(|r| r.trim_start().starts_with('[')) {
        return Ok(plain(Format::Gml));
    }
    xml::Element::parse(head)?;
    Ok(plain(Format::Unknown))
}

/// Format detection for raw bytes: understands gzip (`1f 8b`, decompressed first, evidence of the
/// inner document, `compressed = true`), MATLAB MAT-files (`MATLAB` magic) and all text formats.
pub fn detect_format_bytes(bytes: &[u8]) -> Result<Format> {
    detect_format_info_bytes(bytes).map(|i| i.format)
}

/// Like [`detect_format_bytes`] with version, warnings and evidence.
pub fn detect_format_info_bytes(bytes: &[u8]) -> Result<detect::FormatInfo> {
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let inner = gunzip_if_needed(bytes)?;
        if inner.starts_with(&[0x1f, 0x8b]) {
            return Err(Error::Invalid("nested gzip compression".into()));
        }
        let mut i = detect_format_info_bytes(&inner)?;
        i.compressed = true;
        return Ok(i);
    }
    if bytes.starts_with(b"MATLAB") {
        return Ok(detect::FormatInfo { format: Format::Mat, evidence: "magic bytes", ..Default::default() });
    }
    let text = std::str::from_utf8(bytes).map_err(|e| Error::Invalid(format!("input is neither UTF-8 text nor a MAT-file: {e}")))?;
    detect_format_info(text)
}

/// Read a document, auto-detecting the format.
pub fn read_str(xml: &str) -> Result<Pathway> {
    let info = detect_format_info(xml)?;
    match info.format {
        Format::Sbml if info.version.as_deref().is_some_and(|v| v.starts_with("L1")) => {
            Err(Error::Format { format: "sbml", msg: "SBML Level 1 is not supported (Level 2 and 3 only)".into() })
        }
        Format::BioPax if info.version.as_deref().is_some_and(|v| v != "level3") => Err(Error::Format {
            format: "biopax",
            msg: format!("BioPAX {} is not supported (Level 3 only)", info.version.as_deref().unwrap_or("?")),
        }),
        Format::Kgml => kgml::read_str(xml),
        Format::Sbml => sbml::read_str(xml),
        Format::BioPax => biopax::read_str(xml),
        Format::CobraJson => cobra_json::read_str(xml),
        Format::Gpml => gpml::read_str(xml),
        Format::Metatool => metatool::read_str(xml),
        Format::Mat => Err(Error::Invalid("a MAT-file is binary: use read_bytes or read_file".into())),
        Format::GraphMl | Format::Gml => Err(Error::Invalid("GraphML and GML are output formats only; they cannot be read".into())),
        Format::Unknown => Err(Error::Format {
            format: "unknown",
            msg: format!(
                "not a recognised KGML, SBML, BioPAX, GPML, COBRA JSON or Metatool document ({}; check DOCTYPE / namespace)",
                info.evidence
            ),
        }),
    }
}

/// Maximum size of a gzip-compressed input after decompression.
const MAX_INFLATED: u64 = 1 << 30;

/// Read a document from bytes. Understands gzip-compressed input (`.gz`), MATLAB MAT-files
/// (COBRA models) and all text formats of [`read_str`].
pub fn read_bytes(bytes: &[u8]) -> Result<Pathway> {
    read_bytes_inner(bytes, true)
}

/// Decompress gzip data (magic `1f 8b`); other input is returned unchanged.
pub(crate) fn gunzip_if_needed(bytes: &[u8]) -> Result<std::borrow::Cow<'_, [u8]>> {
    if !bytes.starts_with(&[0x1f, 0x8b]) {
        return Ok(std::borrow::Cow::Borrowed(bytes));
    }
    use std::io::Read;
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(bytes).take(MAX_INFLATED + 1).read_to_end(&mut out)?;
    if out.len() as u64 > MAX_INFLATED {
        return Err(Error::Invalid("decompressed data exceeds 1 GiB".into()));
    }
    Ok(std::borrow::Cow::Owned(out))
}

fn read_bytes_inner(bytes: &[u8], allow_gzip: bool) -> Result<Pathway> {
    if bytes.starts_with(&[0x1f, 0x8b]) {
        if !allow_gzip {
            return Err(Error::Invalid("nested gzip compression".into()));
        }
        return read_bytes_inner(&gunzip_if_needed(bytes)?, false);
    }
    if bytes.starts_with(b"MATLAB") {
        return mat::read_bytes(bytes);
    }
    let text = std::str::from_utf8(bytes).map_err(|e| Error::Invalid(format!("input is neither UTF-8 text nor a MAT-file: {e}")))?;
    read_str(text.trim_start_matches('\u{feff}'))
}

/// Read a file (format detected automatically). `.gz` files and MATLAB `.mat` files work too.
pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    read_bytes(&std::fs::read(path)?)
}

/// Serialise a pathway in the requested format.
pub fn write_string(p: &Pathway, format: Format) -> Result<String> {
    match format {
        Format::Kgml => kgml::write_string(p),
        Format::Sbml => sbml::write_string(p),
        Format::BioPax => biopax::write_string(p),
        Format::CobraJson => cobra_json::write_string(p),
        Format::Gpml => gpml::write_string(p),
        Format::Metatool => metatool::write_string(p),
        Format::Mat => Err(Error::Invalid("writing MAT-files is not supported".into())),
        Format::GraphMl => graphml::write_string(p),
        Format::Gml => gml::write_string(p),
        Format::Unknown => Err(Error::Invalid("choose a concrete output format".into())),
    }
}

/// Write to a file; the format is taken from `format`.
pub fn write_file(p: &Pathway, path: impl AsRef<Path>, format: Format) -> Result<()> {
    std::fs::write(path, write_string(p, format)?)?;
    Ok(())
}

/// Compress bytes with gzip.
pub fn gzip_bytes(data: &[u8]) -> Result<Vec<u8>> {
    use std::io::Write;
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all(data)?;
    Ok(enc.finish()?)
}

/// UTF-8 text of possibly gzip-compressed bytes (`None` if they are not text).
pub fn gunzip_text(bytes: &[u8]) -> Option<String> {
    let raw = gunzip_if_needed(bytes).ok()?;
    String::from_utf8(raw.into_owned()).ok()
}

/// Convert a document from one format to another.
pub fn convert(xml: &str, to: Format) -> Result<String> {
    write_string(&read_str(xml)?, to)
}
