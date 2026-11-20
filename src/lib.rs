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
pub mod fba;
pub mod gpml;
pub mod graph;
pub mod kgml;
pub mod model;
pub mod sbml;
pub mod seq;
pub mod stoich;
pub mod xml;

pub use error::{Error, Result};
pub use model::*;

use std::path::Path;

/// Guess the format of an XML document from its root element.
pub fn detect_format(xml: &str) -> Result<Format> {
    if xml.trim_start().starts_with('{') {
        return Ok(Format::CobraJson);
    }
    let root = xml::Element::parse(xml)?;
    Ok(match root.local_name() {
        "pathway" => Format::Kgml,
        "sbml" => Format::Sbml,
        "RDF" => Format::BioPax,
        "Pathway" => Format::Gpml,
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
        Format::Unknown => Err(Error::Format { format: "unknown", msg: "not a KGML, SBML, BioPAX, GPML or COBRA JSON document".into() }),
    }
}

pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    read_str(&std::fs::read_to_string(path)?)
}

/// Serialise a pathway in the requested format.
pub fn write_string(p: &Pathway, format: Format) -> Result<String> {
    match format {
        Format::Kgml => kgml::write_string(p),
        Format::Sbml => sbml::write_string(p),
        Format::BioPax => biopax::write_string(p),
        Format::CobraJson => cobra_json::write_string(p),
        Format::Gpml => gpml::write_string(p),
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
