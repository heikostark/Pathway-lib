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
pub mod edit;
pub mod error;
pub mod export;
pub mod fba;
pub mod gml;
pub mod gpml;
pub mod graphml;
pub mod graph;
pub mod keggdb;
pub mod kgml;
pub mod mat;
pub mod model;
pub mod sbml;
pub mod seq;
pub mod stoich;
pub mod xml;

pub use error::{Error, Result};
pub use export::{GraphKind, GraphOptions};
pub use keggdb::{KeggDb, KeggEntry, KeggKind, ResolveOptions, ResolveReport};
pub use model::*;

use std::path::Path;

/// Guess the format of an XML document from its root element.
pub fn detect_format(xml: &str) -> Result<Format> {
    let head = xml.trim_start();
    if head.starts_with('{') {
        return Ok(Format::CobraJson);
    }
    if head.starts_with("Creator") || head.strip_prefix("graph").is_some_and(|r| r.trim_start().starts_with('[')) {
        return Ok(Format::Gml);
    }
    let root = xml::Element::parse(xml)?;
    Ok(match root.local_name() {
        "pathway" => Format::Kgml,
        "sbml" => Format::Sbml,
        "RDF" => Format::BioPax,
        "Pathway" => Format::Gpml,
        "graphml" => Format::GraphMl,
        _ => Format::Unknown,
    })
}

/// Read a document, auto-detecting the format.
pub fn read_str(xml: &str) -> Result<Pathway> {
    match detect_format(xml)? {
        Format::Kgml => kgml::read_str(xml),
        Format::Sbml => sbml::read_str(xml),
        Format::BioPax => biopax::read_str(xml),
        Format::CobraJson => cobra_json::read_str(xml),
        Format::Gpml => gpml::read_str(xml),
        Format::Mat => Err(Error::Invalid("a MAT-file is binary: use read_bytes or read_file".into())),
        Format::GraphMl | Format::Gml => Err(Error::Invalid("GraphML and GML are output formats only; they cannot be read".into())),
        Format::Unknown => Err(Error::Format { format: "unknown", msg: "not a KGML, SBML, BioPAX, GPML or COBRA JSON document".into() }),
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

/// Convert a document from one format to another.
pub fn convert(xml: &str, to: Format) -> Result<String> {
    write_string(&read_str(xml)?, to)
}
