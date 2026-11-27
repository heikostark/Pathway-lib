//! Format independent pathway model shared by the KGML, SBML and BioPAX modules.

use crate::error::{Error, Result};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// What an entity represents.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum EntityKind {
    #[default]
    Compound,
    Gene,
    Rna,
    Protein,
    Enzyme,
    Complex,
    Group,
    Map,
    Other,
}

/// Cross reference into an external database, e.g. `("kegg.compound", "C00031")`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Xref {
    pub db: String,
    pub id: String,
}

impl Xref {
    pub fn new(db: impl Into<String>, id: impl Into<String>) -> Self {
        Xref { db: db.into(), id: id.into() }
    }
}

/// Position / appearance of an entity on a pathway map (KGML `<graphics>`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Graphics {
    pub label: Option<String>,
    pub x: f64,
    pub y: f64,
    pub width: f64,
    pub height: f64,
    pub shape: Option<String>,
    pub fg_color: Option<String>,
    pub bg_color: Option<String>,
}

/// A molecular species / gene / complex / sub-map.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Entity {
    pub id: String,
    /// Name as stored in the file (KGML: the KEGG identifiers, e.g. `cpd:C00031`).
    pub name: String,
    /// Readable name, e.g. filled by [`Pathway::resolve_kegg_names`]. Writers for human readable
    /// formats (SBML, BioPAX, GPML, COBRA JSON, GraphML, GML) prefer it over `name`.
    #[serde(default)]
    pub display_name: Option<String>,
    /// Further names / aliases.
    #[serde(default)]
    pub synonyms: Vec<String>,
    pub kind: EntityKind,
    pub compartment: Option<String>,
    pub initial_amount: Option<f64>,
    pub charge: Option<i32>,
    /// Boundary species are excluded from mass balance (SBML `boundaryCondition`).
    pub boundary: bool,
    pub xrefs: Vec<Xref>,
    pub graphics: Option<Graphics>,
    /// Members of a group / complex (entity ids).
    pub components: Vec<String>,
    /// Optional molecular formula (Hill notation) and mass.
    pub formula: Option<String>,
    pub mass: Option<f64>,
    /// Optional sequence (genes / proteins).
    pub sequence: Option<String>,
    /// Free-form format specific extras.
    pub extra: BTreeMap<String, String>,
}

impl Entity {
    /// The name to show: `display_name`, otherwise `name`, otherwise the id.
    pub fn label(&self) -> &str {
        self.display_name.as_deref().filter(|s| !s.is_empty()).unwrap_or(if self.name.is_empty() { &self.id } else { &self.name })
    }

    pub fn new(id: impl Into<String>, name: impl Into<String>, kind: EntityKind) -> Self {
        Entity { id: id.into(), name: name.into(), kind, ..Default::default() }
    }
}

/// Reference to an entity with a stoichiometric coefficient.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StoichRef {
    pub entity: String,
    pub stoichiometry: f64,
}

impl StoichRef {
    pub fn new(entity: impl Into<String>, stoichiometry: f64) -> Self {
        StoichRef { entity: entity.into(), stoichiometry }
    }
}

/// A biochemical reaction / conversion.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Reaction {
    pub id: String,
    /// Name as stored in the file (KGML: the KEGG identifiers, e.g. `rn:R00710`).
    pub name: String,
    /// Readable name, e.g. filled by [`Pathway::resolve_kegg_names`].
    #[serde(default)]
    pub display_name: Option<String>,
    /// Further names / aliases.
    #[serde(default)]
    pub synonyms: Vec<String>,
    pub reversible: bool,
    pub reactants: Vec<StoichRef>,
    pub products: Vec<StoichRef>,
    /// Enzymes / catalysts / regulators (entity ids).
    pub modifiers: Vec<String>,
    pub lower_bound: Option<f64>,
    pub upper_bound: Option<f64>,
    /// Coefficient in the objective function (flux balance analysis).
    pub objective: f64,
    /// Boolean gene-protein-reaction rule, e.g. `(g1 and g2) or g3`.
    pub gene_rule: Option<String>,
    pub xrefs: Vec<Xref>,
    pub extra: BTreeMap<String, String>,
}

impl Reaction {
    /// The name to show: `display_name`, otherwise `name`, otherwise the id.
    pub fn label(&self) -> &str {
        self.display_name.as_deref().filter(|s| !s.is_empty()).unwrap_or(if self.name.is_empty() { &self.id } else { &self.name })
    }

    pub fn new(id: impl Into<String>, reversible: bool) -> Self {
        let id = id.into();
        Reaction { name: id.clone(), id, reversible, ..Default::default() }
    }

    /// Effective flux bounds, falling back to the default for the direction.
    pub fn bounds(&self, default_bound: f64) -> (f64, f64) {
        let lb = self.lower_bound.unwrap_or(if self.reversible { -default_bound } else { 0.0 });
        let ub = self.upper_bound.unwrap_or(default_bound);
        (lb, ub)
    }
}

/// A relation between two entities (KGML `<relation>`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Relation {
    pub from: String,
    pub to: String,
    /// `PPrel`, `ECrel`, `GErel`, `PCrel`, `maplink`, `activation`, ...
    pub kind: String,
    pub subtypes: Vec<(String, String)>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Compartment {
    pub id: String,
    pub name: String,
    pub size: Option<f64>,
}

/// Which file format a pathway was read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Format {
    #[default]
    Unknown,
    Kgml,
    Sbml,
    BioPax,
    CobraJson,
    Gpml,
    /// MATLAB MAT-file of a COBRA model (read only).
    Mat,
    /// Metatool input file (`-ENZREV`, `-ENZIRREV`, `-METINT`, `-METEXT`, `-CAT`).
    Metatool,
    /// GraphML export (write only).
    GraphMl,
    /// GML export (write only).
    Gml,
}

/// A free-text comment, optionally tagged with its origin (GPML `Source`, COBRA `notes` key).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Default)]
pub struct Comment {
    /// Origin / category of the comment (empty if the format has none).
    pub source: String,
    pub text: String,
}

/// Descriptive information about a pathway or model (who, when, where from, under which
/// licence). Dates are kept verbatim as written in the source file because the formats use
/// different notations (e.g. `2012-05-16T10:00:00Z`, `5/16/2012`, `Mar 25, 2011 17:54:42 +0900`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Metadata {
    /// Free-text description.
    pub description: Option<String>,
    /// Version / revision of the pathway (GPML `Version`, COBRA `version`).
    pub version: Option<String>,
    /// Creation date (KGML header comment, SBML `dcterms:created`).
    pub created: Option<String>,
    /// Last modification date (GPML `Last-Modified`, SBML `dcterms:modified`).
    pub last_modified: Option<String>,
    /// Authors / creators.
    pub authors: Vec<String>,
    pub maintainer: Option<String>,
    pub email: Option<String>,
    pub license: Option<String>,
    /// Originating database or provider (GPML `Data-Source`, BioPAX `dataSource`).
    pub data_source: Option<String>,
    /// URL of the pathway page (KGML `link`).
    pub link: Option<String>,
    /// URL of the pathway image (KGML `image`).
    pub image: Option<String>,
    /// Cross-references of the pathway itself (e.g. `taxonomy:9606`, `kegg.pathway:hsa00010`).
    pub xrefs: Vec<Xref>,
    /// Further comments.
    pub comments: Vec<Comment>,
}

/// A pathway / model: the central type of the library.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Pathway {
    pub id: String,
    pub name: String,
    pub title: Option<String>,
    pub organism: Option<String>,
    pub source: Format,
    /// Descriptive metadata (description, dates, authors, licence, links, ...).
    #[serde(default)]
    pub meta: Metadata,
    pub compartments: Vec<Compartment>,
    pub entities: Vec<Entity>,
    pub reactions: Vec<Reaction>,
    pub relations: Vec<Relation>,
    /// Global numeric parameters (SBML `<parameter>`), e.g. flux bounds.
    pub parameters: BTreeMap<String, f64>,
    pub extra: BTreeMap<String, String>,
}

impl Pathway {
    pub fn new(id: impl Into<String>, name: impl Into<String>) -> Self {
        Pathway { id: id.into(), name: name.into(), ..Default::default() }
    }

    pub fn entity(&self, id: &str) -> Option<&Entity> {
        self.entities.iter().find(|e| e.id == id)
    }

    pub fn entity_mut(&mut self, id: &str) -> Option<&mut Entity> {
        self.entities.iter_mut().find(|e| e.id == id)
    }

    pub fn reaction(&self, id: &str) -> Option<&Reaction> {
        self.reactions.iter().find(|r| r.id == id)
    }

    pub fn reaction_mut(&mut self, id: &str) -> Option<&mut Reaction> {
        self.reactions.iter_mut().find(|r| r.id == id)
    }

    pub fn compartment(&self, id: &str) -> Option<&Compartment> {
        self.compartments.iter().find(|c| c.id == id)
    }

    pub(crate) fn id_in_use(&self, id: &str) -> bool {
        self.entity(id).is_some()
            || self.reaction(id).is_some()
            || self.compartment(id).is_some()
    }

    /// Check internal consistency (dangling references, duplicate ids).
    pub fn validate(&self) -> Result<()> {
        let mut seen = std::collections::HashSet::new();
        let ids = self
            .entities
            .iter()
            .map(|e| &e.id)
            .chain(self.reactions.iter().map(|r| &r.id))
            .chain(self.compartments.iter().map(|c| &c.id));
        for id in ids {
            if !seen.insert(id.as_str()) {
                return Err(Error::DuplicateId(id.clone()));
            }
        }
        for r in &self.reactions {
            for s in r.reactants.iter().chain(&r.products) {
                if self.entity(&s.entity).is_none() {
                    return Err(Error::UnknownEntity(s.entity.clone()));
                }
            }
            for m in &r.modifiers {
                if self.entity(m).is_none() {
                    return Err(Error::UnknownEntity(m.clone()));
                }
            }
        }
        for e in &self.entities {
            if let Some(c) = &e.compartment {
                if self.compartment(c).is_none() {
                    return Err(Error::UnknownCompartment(c.clone()));
                }
            }
            for m in &e.components {
                if self.entity(m).is_none() {
                    return Err(Error::UnknownEntity(m.clone()));
                }
            }
        }
        for rel in &self.relations {
            for id in [&rel.from, &rel.to] {
                if self.entity(id).is_none() {
                    return Err(Error::UnknownEntity(id.clone()));
                }
            }
        }
        Ok(())
    }

    /// Serialise the whole model as JSON (via `serde_json`).
    pub fn to_json(&self) -> Result<String> {
        Ok(serde_json::to_string_pretty(self)?)
    }

    pub fn from_json(s: &str) -> Result<Pathway> {
        Ok(serde_json::from_str(s)?)
    }
}

/// Parse `"C00031 C00022"`‑style KEGG names, e.g. `"cpd:C00031 cpd:C00022"` into xrefs.
pub(crate) fn kegg_xrefs(name: &str) -> Vec<Xref> {
    name.split_whitespace()
        .filter_map(|tok| {
            let (db, id) = tok.split_once(':')?;
            let db = match db {
                "cpd" => "kegg.compound",
                "gl" => "kegg.glycan",
                "dr" => "kegg.drug",
                "rn" => "kegg.reaction",
                "ec" => "ec-code",
                "ko" => "kegg.orthology",
                "path" => "kegg.pathway",
                other => other,
            };
            Some(Xref::new(db, id))
        })
        .collect()
}
