//! KEGG flat-file databases (`compound`, `glycan`, `reaction`, `enzyme`, `drug`) and name
//! resolution for pathways.
//!
//! KGML stores only identifiers (`cpd:C00031`, `rn:R00710`, `ec:1.1.1.1`). The KEGG LIGAND flat
//! files (as downloaded from the KEGG FTP/REST service, e.g. `https://rest.kegg.jp/list/...` or
//! `get/...`) contain names, formulas, masses, equations and cross-references. Load them with
//! [`KeggDb`] and apply them with [`Pathway::resolve_kegg_names`](crate::Pathway::resolve_kegg_names).
//!
//! ```no_run
//! # fn main() -> pathwaykit::Result<()> {
//! use pathwaykit::{KeggDb, ResolveOptions, read_file};
//! let mut db = KeggDb::new();
//! for f in ["compound", "glycan", "reaction", "enzyme"] {
//!     db.load_file(f)?; // also works with .gz
//! }
//! let mut p = read_file("hsa00010.xml")?;
//! let report = p.resolve_kegg_names(&db, &ResolveOptions::default());
//! println!("{} entities and {} reactions resolved", report.entities, report.reactions);
//! # Ok(()) }
//! ```

use crate::error::{Error, Result};
use crate::model::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

/// Kind of a KEGG database entry (last word of the `ENTRY` line).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum KeggKind {
    Compound,
    Glycan,
    Drug,
    Reaction,
    Enzyme,
    Other(String),
}

/// One record of a KEGG flat file.
#[derive(Debug, Clone, PartialEq)]
pub struct KeggEntry {
    /// `C00031`, `G00001`, `D00001`, `R00710` or an EC number without prefix (`1.1.1.1`).
    pub id: String,
    pub kind: KeggKind,
    /// All names (`NAME` field), first is the primary one.
    pub names: Vec<String>,
    /// All fields by key (`FORMULA`, `EQUATION`, `DBLINKS`, ...), one string per line, trimmed.
    pub fields: BTreeMap<String, Vec<String>>,
}

impl KeggEntry {
    /// Raw lines of a field.
    pub fn field(&self, key: &str) -> Option<&[String]> {
        self.fields.get(key).map(Vec::as_slice)
    }
    /// A field joined into one line.
    pub fn text(&self, key: &str) -> Option<String> {
        self.field(key).map(|l| l.join(" ")).filter(|s| !s.is_empty())
    }
    /// Primary name; reactions without `NAME` fall back to their `DEFINITION`, glycans without
    /// `NAME` to their `COMPOSITION` (e.g. `(GlcN)1 (Ino(acyl)-P)1`).
    pub fn name(&self) -> Option<String> {
        self.names.first().cloned().or_else(|| self.text("DEFINITION")).or_else(|| if self.kind == KeggKind::Glycan { self.text("COMPOSITION") } else { None })
    }
    pub fn formula(&self) -> Option<String> {
        self.text("FORMULA")
    }
    pub fn exact_mass(&self) -> Option<f64> {
        self.text("EXACT_MASS").and_then(|t| t.split_whitespace().next().and_then(|n| n.parse().ok()))
    }
    /// Molecular weight (compounds) or mass of a glycan (first number of `MASS`).
    pub fn mol_weight(&self) -> Option<f64> {
        self.text("MOL_WEIGHT").or_else(|| self.text("MASS")).and_then(|t| t.split_whitespace().next().and_then(|n| n.parse().ok()))
    }
    pub fn equation(&self) -> Option<String> {
        self.text("EQUATION")
    }
    /// EC numbers listed in the `ENZYME` field of a reaction / compound.
    pub fn enzymes(&self) -> Vec<String> {
        self.field("ENZYME").map(|l| l.iter().flat_map(|s| s.split_whitespace()).map(str::to_string).collect()).unwrap_or_default()
    }
    /// `DBLINKS` as `(database, ids)`.
    pub fn dblinks(&self) -> Vec<(String, Vec<String>)> {
        let mut out: Vec<(String, Vec<String>)> = Vec::new();
        for line in self.field("DBLINKS").unwrap_or_default() {
            match line.split_once(": ") {
                Some((db, ids)) if !db.contains(' ') || db.chars().all(|c| c.is_alphanumeric() || " -_.".contains(c)) => {
                    out.push((db.trim().to_string(), ids.split_whitespace().map(str::to_string).collect()))
                }
                _ => {
                    if let Some(last) = out.last_mut() {
                        last.1.extend(line.split_whitespace().map(str::to_string));
                    }
                }
            }
        }
        out
    }
}

/// A set of KEGG flat-file entries, searchable by identifier.
#[derive(Debug, Clone, Default)]
pub struct KeggDb {
    entries: HashMap<String, KeggEntry>,
}

/// Normalise `cpd:C00031`, `EC 1.1.1.1`, `ec:1.1.1.1`, `rn:R00710`, ... to the entry id.
fn normalize(id: &str) -> String {
    let id = id.trim();
    for p in ["cpd:", "gl:", "dr:", "rn:", "ec:", "EC ", "EC:", "ec "] {
        if let Some(r) = id.strip_prefix(p) {
            return r.trim().to_string();
        }
    }
    id.to_string()
}

impl KeggDb {
    pub fn new() -> Self {
        Self::default()
    }

    /// Parse flat-file text and add its records; returns the number of records read.
    /// Records are separated by `///`. Existing entries with the same id are replaced.
    pub fn parse(&mut self, text: &str) -> Result<usize> {
        let mut n = 0;
        let mut cur: Option<KeggEntry> = None;
        let mut key = String::new();
        let finish = |e: Option<KeggEntry>, db: &mut KeggDb, n: &mut usize| {
            if let Some(mut e) = e {
                e.names = e.fields.get("NAME").map(|l| l.iter().map(|s| s.trim_end_matches(';').trim().to_string()).filter(|s| !s.is_empty()).collect()).unwrap_or_default();
                db.entries.insert(e.id.clone(), e);
                *n += 1;
            }
        };
        for line in text.lines() {
            if line.starts_with("///") {
                finish(cur.take(), self, &mut n);
                continue;
            }
            if let Some(rest) = line.strip_prefix("ENTRY") {
                finish(cur.take(), self, &mut n);
                let toks: Vec<&str> = rest.split_whitespace().collect();
                let (id, kind) = match toks.as_slice() {
                    ["EC", id, rest @ ..] => (id.to_string(), rest.last().copied().unwrap_or("Enzyme")),
                    [id, rest @ ..] => (id.to_string(), rest.last().copied().unwrap_or("")),
                    [] => continue,
                };
                let kind = match kind {
                    "Compound" => KeggKind::Compound,
                    "Glycan" => KeggKind::Glycan,
                    "Drug" => KeggKind::Drug,
                    "Reaction" => KeggKind::Reaction,
                    "Enzyme" => KeggKind::Enzyme,
                    o => KeggKind::Other(o.to_string()),
                };
                cur = Some(KeggEntry { id, kind, names: Vec::new(), fields: BTreeMap::new() });
                key = "ENTRY".into();
                continue;
            }
            let Some(e) = cur.as_mut() else { continue };
            if line.trim().is_empty() {
                continue;
            }
            // a new field starts in column 0; indented lines continue the current one
            if !line.starts_with(' ') {
                let (k, v) = line.split_at(line.find(' ').unwrap_or(line.len()));
                key = k.to_string();
                e.fields.entry(key.clone()).or_default().push(v.trim().to_string());
            } else if let Some(v) = e.fields.get_mut(&key) {
                v.push(line.trim().to_string());
            }
        }
        finish(cur.take(), self, &mut n);
        Ok(n)
    }

    /// Load a flat file (plain text or gzip); returns the number of records read.
    pub fn load_file(&mut self, path: impl AsRef<Path>) -> Result<usize> {
        let bytes = std::fs::read(path)?;
        let bytes = crate::gunzip_if_needed(&bytes)?;
        let text = std::str::from_utf8(&bytes).map_err(|e| Error::Invalid(format!("KEGG flat file is not UTF-8: {e}")))?;
        self.parse(text)
    }

    /// Load several files into a new database.
    pub fn from_files<P: AsRef<Path>>(paths: &[P]) -> Result<Self> {
        let mut db = Self::new();
        for p in paths {
            db.load_file(p)?;
        }
        Ok(db)
    }

    /// Look up an entry by id (`C00031`, `cpd:C00031`, `R00710`, `ec:1.1.1.1`, `EC 1.1.1.1`, ...).
    pub fn get(&self, id: &str) -> Option<&KeggEntry> {
        self.entries.get(&normalize(id))
    }
    pub fn len(&self) -> usize {
        self.entries.len()
    }
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
    /// Number of entries of one kind.
    pub fn count(&self, kind: &KeggKind) -> usize {
        self.entries.values().filter(|e| &e.kind == kind).count()
    }
    pub fn entries(&self) -> impl Iterator<Item = &KeggEntry> {
        self.entries.values()
    }
}

// ───────────────────────── name resolution ─────────────────────────

/// What [`Pathway::resolve_kegg_names`] does.
#[derive(Debug, Clone)]
pub struct ResolveOptions {
    /// Replace `display_name`/`formula`/`mass` that are already set (default `false`).
    pub overwrite: bool,
    /// Add formula, masses, synonyms, EC numbers and cross-references from the database (default `true`).
    pub add_details: bool,
    /// Set the coefficients of KGML reactions from the `EQUATION` of the reaction database where they are
    /// plain numbers (KGML has no stoichiometry; `n`, `(n+1)` are skipped). Only for reactions with exactly one KEGG id (default `true`).
    pub apply_stoichiometry: bool,
    /// For entities without database entry (genes, orthologs, maps) use the label of the map:
    /// first gene symbol (`ALDOA, ALDA, ...` → `ALDOA`) or the map title (default `true`).
    pub labels_from_graphics: bool,
}

impl Default for ResolveOptions {
    fn default() -> Self {
        ResolveOptions { overwrite: false, add_details: true, apply_stoichiometry: true, labels_from_graphics: true }
    }
}

/// Result of [`Pathway::resolve_kegg_names`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ResolveReport {
    /// Entities / reactions found in the database.
    pub entities: usize,
    pub reactions: usize,
    /// Entities / reactions that carry KEGG ids none of which is in the database (their ids).
    pub unresolved_entities: Vec<String>,
    pub unresolved_reactions: Vec<String>,
    /// Entities that got a name from the map label.
    pub labeled_from_graphics: usize,
    /// Reaction participants whose coefficient was changed.
    pub stoichiometry_updated: usize,
}

fn is_digits(s: &str, n: usize) -> bool {
    s.len() == n && s.bytes().all(|b| b.is_ascii_digit())
}

fn is_ec(s: &str) -> bool {
    let p: Vec<&str> = s.split('.').collect();
    p.len() == 4 && p.iter().take(3).all(|x| !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit())) && !p[3].is_empty() && p[3].bytes().all(|b| b.is_ascii_digit() || b == b'n')
}

/// KEGG ids that can be looked up: from the name tokens (`cpd:C00031`, bare `C00031`, `ec:1.1.1.1`)
/// and from cross-references.
fn lookup_ids(name: &str, xrefs: &[Xref]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for tok in name.split_whitespace() {
        let id = match tok.split_once(':') {
            Some(("cpd" | "gl" | "dr" | "rn" | "ec", id)) => id.to_string(),
            Some(_) => continue,
            None => tok.to_string(),
        };
        let b = id.as_bytes();
        let ok = (b.len() == 6 && matches!(b[0], b'C' | b'G' | b'D' | b'R') && is_digits(&id[1..], 5)) || is_ec(&id);
        if ok {
            out.push(id);
        }
    }
    for x in xrefs {
        if matches!(x.db.as_str(), "kegg.compound" | "kegg.glycan" | "kegg.drug" | "kegg.reaction" | "ec-code") {
            out.push(x.id.clone());
        }
    }
    let mut seen = HashSet::new();
    out.retain(|i| seen.insert(i.clone()));
    out
}

fn xref_db(db: &str) -> String {
    match db {
        "CAS" => "cas",
        "PubChem" => "pubchem.substance",
        "ChEBI" => "chebi",
        "ChEMBL" => "chembl.compound",
        "KNApSAcK" => "knapsack",
        "PDB-CCD" => "pdbccd",
        "3DMET" => "3dmet",
        "NIKKAJI" => "nikkaji",
        "LIPIDMAPS" => "lipidmaps",
        "LipidBank" => "lipidbank",
        "UM-BBD" => "umbbd",
        "ExPASy" | "IUBMB" => "ec-code",
        "UniProt" => "uniprot",
        "BRENDA" => "brenda",
        "ExplorEnz" => "explorenz",
        "PDB" => "pdb",
        "RHEA" => "rhea",
        "GlyTouCan" => "glytoucan",
        "GlycomeDB" => "glycomedb",
        "CCSD" => "ccsd",
        "JCGGDB" => "jcggdb",
        o => return o.to_lowercase().replace(' ', "_"),
    }
    .to_string()
}

fn add_xref(list: &mut Vec<Xref>, x: Xref) {
    if !list.contains(&x) {
        list.push(x);
    }
}

fn add_synonym(list: &mut Vec<String>, primary: &Option<String>, s: &str) {
    if !s.is_empty() && primary.as_deref() != Some(s) && !list.iter().any(|x| x == s) {
        list.push(s.to_string());
    }
}

/// Parse `2 C00001 + C00002 <=> ...` into coefficient maps; ids with a non-numeric coefficient get `None`.
fn parse_equation(eq: &str) -> Option<(HashMap<String, Option<f64>>, HashMap<String, Option<f64>>)> {
    let (l, r) = eq.split_once("<=>").or_else(|| eq.split_once("=>")).or_else(|| eq.split_once("<="))?;
    let side = |s: &str| {
        let mut m: HashMap<String, Option<f64>> = HashMap::new();
        for term in s.split(" + ") {
            let t: Vec<&str> = term.split_whitespace().collect();
            let (coef, id) = match t.as_slice() {
                [id] => (Some(1.0), *id),
                [c, id] => (c.parse::<f64>().ok(), *id),
                _ => continue,
            };
            let e = m.entry(id.to_string()).or_insert(Some(0.0));
            *e = match (*e, coef) {
                (Some(a), Some(b)) => Some(a + b),
                _ => None,
            };
        }
        m
    };
    Some((side(l), side(r)))
}

impl Pathway {
    /// Resolve KEGG identifiers (`cpd:`, `gl:`, `dr:`, `ec:`, `rn:` tokens in `name`, and
    /// `kegg.*`/`ec-code` cross-references) with a [`KeggDb`]:
    ///
    /// * `display_name` and `synonyms` from `NAME` (compounds, glycans, drugs, reactions, enzymes);
    ///   reactions without a name use their `DEFINITION`.
    /// * with `add_details`: `formula`, `mass` (molecular weight, glycan mass), `extra["kegg_exact_mass"]`,
    ///   cross-references from `DBLINKS` (CAS, ChEBI, PubChem, ...), EC numbers of reactions,
    ///   `extra["equation"]`/`["definition"]` of reactions, `extra["sysname"]`/`["class"]` of enzymes.
    /// * with `apply_stoichiometry`: coefficients from the reaction `EQUATION`.
    /// * with `labels_from_graphics`: names for genes/orthologs/maps from the map labels.
    ///
    /// `name` and the ids themselves are never changed, so KGML written afterwards is identical.
    /// For entities with several ids the first id found provides the primary name, the names of all
    /// others become synonyms.
    pub fn resolve_kegg_names(&mut self, db: &KeggDb, opts: &ResolveOptions) -> ResolveReport {
        let mut rep = ResolveReport::default();
        for e in &mut self.entities {
            let ids = lookup_ids(&e.name, &e.xrefs);
            let found: Vec<&KeggEntry> = ids.iter().filter_map(|i| db.get(i)).collect();
            if found.is_empty() {
                if !ids.is_empty() {
                    rep.unresolved_entities.push(e.id.clone());
                }
                if opts.labels_from_graphics && (e.display_name.is_none() || opts.overwrite) {
                    if let Some(l) = graphics_label(e) {
                        e.display_name = Some(l);
                        rep.labeled_from_graphics += 1;
                    }
                }
                continue;
            }
            rep.entities += 1;
            if e.display_name.is_none() || opts.overwrite {
                e.display_name = found.iter().find_map(|k| k.name());
            }
            let primary = e.display_name.clone();
            for k in &found {
                for n in &k.names {
                    add_synonym(&mut e.synonyms, &primary, n);
                }
            }
            if opts.add_details {
                let k = found[0];
                if e.formula.is_none() || opts.overwrite {
                    e.formula = found.iter().find_map(|k| k.formula()).or(e.formula.take());
                }
                if e.mass.is_none() || opts.overwrite {
                    e.mass = found.iter().find_map(|k| k.mol_weight()).or(e.mass);
                }
                if let Some(m) = k.exact_mass() {
                    e.extra.insert("kegg_exact_mass".into(), m.to_string());
                }
                for (key, field) in [("sysname", "SYSNAME"), ("class", "CLASS"), ("composition", "COMPOSITION")] {
                    if let Some(t) = k.field(field) {
                        e.extra.insert(key.to_string(), t.iter().map(|s| s.trim_end_matches(';')).collect::<Vec<_>>().join("; "));
                    }
                }
                for k in &found {
                    for (d, v) in k.dblinks() {
                        for id in v {
                            let id = if d == "ChEBI" { format!("CHEBI:{id}") } else { id };
                            add_xref(&mut e.xrefs, Xref::new(xref_db(&d), id));
                        }
                    }
                }
            }
        }

        // map from entity id to its compound ids, for the stoichiometry step
        let compound_ids: HashMap<String, Vec<String>> = self.entities.iter().map(|e| (e.id.clone(), lookup_ids(&e.name, &e.xrefs))).collect();
        for r in &mut self.reactions {
            let ids = lookup_ids(&r.name, &r.xrefs);
            let found: Vec<&KeggEntry> = ids.iter().filter_map(|i| db.get(i)).filter(|k| k.kind == KeggKind::Reaction).collect();
            if found.is_empty() {
                if !ids.is_empty() {
                    rep.unresolved_reactions.push(r.id.clone());
                }
                continue;
            }
            rep.reactions += 1;
            if r.display_name.is_none() || opts.overwrite {
                r.display_name = found.iter().find_map(|k| k.name());
            }
            let primary = r.display_name.clone();
            for k in &found {
                for n in &k.names {
                    add_synonym(&mut r.synonyms, &primary, n);
                }
            }
            if opts.add_details {
                for k in &found {
                    for ec in k.enzymes() {
                        add_xref(&mut r.xrefs, Xref::new("ec-code", ec));
                    }
                    for (d, v) in k.dblinks() {
                        for id in v {
                            add_xref(&mut r.xrefs, Xref::new(xref_db(&d), id));
                        }
                    }
                }
                if let Some(eq) = found[0].equation() {
                    r.extra.insert("equation".into(), eq);
                }
                if let Some(d) = found[0].text("DEFINITION") {
                    r.extra.insert("definition".into(), d);
                }
            }
            if opts.apply_stoichiometry && found.len() == 1 {
                if let Some((left, right)) = found[0].equation().as_deref().and_then(parse_equation) {
                    let coef = |entity: &str| -> Option<f64> {
                        compound_ids.get(entity)?.iter().find_map(|c| left.get(c).or_else(|| right.get(c)).copied().flatten())
                    };
                    for s in r.reactants.iter_mut().chain(r.products.iter_mut()) {
                        if let Some(c) = coef(&s.entity) {
                            if c > 0.0 && (s.stoichiometry - c).abs() > 1e-12 {
                                s.stoichiometry = c;
                                rep.stoichiometry_updated += 1;
                            }
                        }
                    }
                }
            }
        }
        rep
    }
}

/// Name from the map label: first gene symbol or map title; `None` if the label is just an id.
fn graphics_label(e: &Entity) -> Option<String> {
    let l = e.graphics.as_ref()?.label.as_deref()?.trim();
    let l = l.strip_prefix("TITLE:").unwrap_or(l).trim();
    let first = match e.kind {
        EntityKind::Map | EntityKind::Group | EntityKind::Other => l,
        _ => l.split(',').next().unwrap_or(l).trim(),
    };
    let first = first.trim_end_matches('.').trim();
    let local = |t: &str| t.rsplit(':').next().unwrap_or(t).to_string();
    let looks_like_id = {
        let b = first.as_bytes();
        (b.len() == 6 && matches!(b[0], b'C' | b'G' | b'D' | b'R' | b'K') && is_digits(&first[1..], 5)) || is_ec(first)
    };
    (!first.is_empty() && !looks_like_id && !e.name.split_whitespace().any(|t| local(t) == first)).then(|| first.to_string())
}
