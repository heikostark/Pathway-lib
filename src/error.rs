//! Error type shared by all modules.

use thiserror::Error;

/// Errors produced by `pathwaykit`.
#[derive(Debug, Error)]
pub enum Error {
    /// Low level XML problem (malformed document, bad escape, ...).
    #[error("XML error: {0}")]
    Xml(String),
    /// File system / stream problem.
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    /// The document is well-formed XML but not a valid KGML / SBML / BioPAX document.
    #[error("invalid {format} document: {msg}")]
    Format { format: &'static str, msg: String },
    /// A referenced entity does not exist.
    #[error("unknown entity '{0}'")]
    UnknownEntity(String),
    /// A referenced reaction does not exist.
    #[error("unknown reaction '{0}'")]
    UnknownReaction(String),
    /// A referenced compartment does not exist.
    #[error("unknown compartment '{0}'")]
    UnknownCompartment(String),
    /// An id is already in use.
    #[error("duplicate id '{0}'")]
    DuplicateId(String),
    /// Invalid argument / inconsistent edit.
    #[error("{0}")]
    Invalid(String),
    /// JSON (de)serialisation problem.
    #[error("JSON error: {0}")]
    Json(#[from] serde_json::Error),
    /// The LP solver failed (infeasible, unbounded, ...).
    #[error("optimisation failed: {0}")]
    Solver(String),
}

impl From<quick_xml::Error> for Error {
    fn from(e: quick_xml::Error) -> Self {
        Error::Xml(e.to_string())
    }
}

impl From<quick_xml::events::attributes::AttrError> for Error {
    fn from(e: quick_xml::events::attributes::AttrError) -> Self {
        Error::Xml(e.to_string())
    }
}

impl From<quick_xml::escape::EscapeError> for Error {
    fn from(e: quick_xml::escape::EscapeError) -> Self {
        Error::Xml(e.to_string())
    }
}

pub type Result<T> = std::result::Result<T, Error>;

pub(crate) fn format_err(format: &'static str, msg: impl Into<String>) -> Error {
    Error::Format {
        format,
        msg: msg.into(),
    }
}
