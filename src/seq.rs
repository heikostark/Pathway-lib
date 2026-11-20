//! Sequence and chemistry helpers on top of `rust-bio` (`bio`) and `bio_files`.

use crate::error::{Error, Result};
use crate::model::Pathway;
use bio::io::fasta;
use bio_files::Sdf;
use std::collections::BTreeMap;
use std::io::{BufRead, Write};

/// Molecular formula in Hill notation and molecular mass (g/mol) computed from an SDF record.
/// Note: only explicit atoms are counted — SDF files without explicit hydrogens give a
/// formula without the implicit ones.
pub fn formula_from_sdf(sdf_text: &str) -> Result<(String, f64)> {
    let sdf = Sdf::new(sdf_text).map_err(|e| Error::Invalid(format!("cannot parse SDF: {e}")))?;
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    let mut mass = 0.0f64;
    for a in &sdf.atoms {
        *counts.entry(a.element.to_letter()).or_default() += 1;
        mass += a.element.atomic_weight() as f64;
    }
    Ok((hill(&counts), mass))
}

/// Hill order: C first, then H, then the rest alphabetically (alphabetical only if no carbon).
fn hill(counts: &BTreeMap<String, u32>) -> String {
    let mut out = String::new();
    let push = |out: &mut String, sym: &str, n: u32| {
        out.push_str(sym);
        if n > 1 {
            out.push_str(&n.to_string());
        }
    };
    if let Some(&c) = counts.get("C") {
        push(&mut out, "C", c);
        if let Some(&h) = counts.get("H") {
            push(&mut out, "H", h);
        }
        for (s, &n) in counts.iter().filter(|(s, _)| *s != "C" && *s != "H") {
            push(&mut out, s, n);
        }
    } else {
        for (s, &n) in counts {
            push(&mut out, s, n);
        }
    }
    out
}

/// GC content (0..1) of a nucleotide sequence.
pub fn gc_content(seq: &str) -> f32 {
    bio::seq_analysis::gc::gc_content(seq.as_bytes())
}

fn carries_sequence(k: crate::model::EntityKind) -> bool {
    use crate::model::EntityKind::*;
    matches!(k, Gene | Rna | Protein | Enzyme | Other)
}

impl Pathway {
    /// Compute formula and mass from an SDF record and store them on the entity.
    pub fn attach_sdf(&mut self, entity: &str, sdf_text: &str) -> Result<()> {
        let (formula, mass) = formula_from_sdf(sdf_text)?;
        let e = self.entity_mut(entity).ok_or_else(|| Error::UnknownEntity(entity.into()))?;
        e.formula = Some(formula);
        e.mass = Some(mass);
        Ok(())
    }

    /// Attach sequences from a FASTA stream. A record is matched to an entity if its id equals
    /// the entity id, the entity name (any whitespace separated token) or a cross-reference id; a record id
    /// without database prefix also matches the local part of a prefixed name. Only gene, RNA,
    /// protein and enzyme-like entities receive sequences. Returns the number of entities that received a sequence.
    pub fn attach_fasta<R: BufRead>(&mut self, reader: R) -> Result<usize> {
        let mut n = 0;
        for rec in fasta::Reader::from_bufread(reader).records() {
            let rec = rec.map_err(|e| Error::Invalid(format!("FASTA error: {e}")))?;
            let rid = rec.id();
            let seq = String::from_utf8_lossy(rec.seq()).into_owned();
            for e in self.entities.iter_mut().filter(|e| carries_sequence(e.kind)) {
                // exact matches only; an id without a database prefix (`10`) may match the
                // local part of a prefixed name (`hsa:10`), a prefixed id (`hsa:10`) never
                // matches another organism's `mmu:10`
                let exact = e.id == rid
                    || e.name.split_whitespace().any(|t| t == rid)
                    || e.xrefs.iter().any(|x| x.id == rid || format!("{}:{}", x.db, x.id) == rid);
                let local = !rid.contains(':')
                    && e.name.split_whitespace().chain(std::iter::once(e.id.as_str())).any(|t| t.rsplit(':').next() == Some(rid));
                if (exact || local) && e.sequence.is_none() {
                    e.sequence = Some(seq.clone());
                    n += 1;
                }
            }
        }
        Ok(n)
    }

    /// Write all entity sequences as FASTA.
    pub fn write_fasta<W: Write>(&self, writer: W) -> Result<usize> {
        let mut w = fasta::Writer::new(writer);
        let mut n = 0;
        for e in &self.entities {
            if let Some(s) = &e.sequence {
                w.write(&e.id, Some(&e.name), s.as_bytes())?;
                n += 1;
            }
        }
        Ok(n)
    }
}
