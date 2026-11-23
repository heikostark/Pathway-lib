//! MATLAB level 5 MAT-file reader for COBRA Toolbox models (`e_coli_core.mat`, `.mat` files
//! from BiGG / the COBRA model repository).
//!
//! Only reading is supported. The file must contain a struct with the COBRA fields
//! (`rxns`, `mets`, `S`, `lb`, `ub`, `c`, `genes`, `grRules`, ...). Both plain and
//! zlib-compressed (`miCOMPRESSED`) data elements are understood, little and big endian.
//! MAT files of version 7.3 (HDF5 containers) are rejected with a clear error.
//!
//! Mapping: `mets` → compounds (names, formulas, charges, compartment from the id suffix
//! `_c` / `[c]`), `genes` → gene entities, `rxns` → reactions with stoichiometry from `S`,
//! flux bounds from `lb`/`ub`, objective from `c`, gene rule from `grRules`, `subSystems`
//! → `extra["subsystem"]`.

use crate::error::{Result, format_err};
use crate::model::*;
use std::io::Read;
use std::path::Path;

const FMT: &str = "MAT";
const MAX_DEPTH: usize = 32;
/// Upper limit for the decompressed size of one compressed element.
const MAX_INFLATED: u64 = 1 << 30;

#[derive(Debug, Clone)]
enum Value {
    Num { dims: Vec<usize>, data: Vec<f64> },
    Sparse { rows: usize, cols: usize, entries: Vec<(usize, usize, f64)> },
    Char { rows: Vec<String> },
    Cell { items: Vec<Value> },
    Struct { fields: Vec<(String, Vec<Value>)> },
    Other,
}

struct Cur<'a> {
    b: &'a [u8],
    pos: usize,
    le: bool,
}

impl<'a> Cur<'a> {
    fn left(&self) -> usize {
        self.b.len() - self.pos
    }
    fn u32(&mut self) -> Result<u32> {
        let s = self.b.get(self.pos..self.pos + 4).ok_or_else(|| format_err(FMT, "truncated file"))?;
        self.pos += 4;
        let a = [s[0], s[1], s[2], s[3]];
        Ok(if self.le { u32::from_le_bytes(a) } else { u32::from_be_bytes(a) })
    }
    /// Next data element: `(type, payload)`; `None` at the end.
    fn element(&mut self) -> Result<Option<(u32, &'a [u8])>> {
        if self.left() == 0 {
            return Ok(None);
        }
        let word = self.u32()?;
        if word >> 16 != 0 {
            // small element: type and size packed in the tag, data in the next four bytes
            let n = (word >> 16) as usize;
            let ty = word & 0xffff;
            let data = self.b.get(self.pos..self.pos + 4).ok_or_else(|| format_err(FMT, "truncated file"))?;
            self.pos += 4;
            if n > 4 {
                return Err(format_err(FMT, "invalid small data element"));
            }
            return Ok(Some((ty, &data[..n])));
        }
        let n = self.u32()? as usize;
        let data = self
            .b
            .get(self.pos..self.pos.checked_add(n).ok_or_else(|| format_err(FMT, "invalid element size"))?)
            .ok_or_else(|| format_err(FMT, "truncated file"))?;
        self.pos += n;
        let pad = (8 - n % 8) % 8;
        self.pos = (self.pos + pad).min(self.b.len());
        Ok(Some((word, data)))
    }
    fn expect(&mut self) -> Result<(u32, &'a [u8])> {
        self.element()?.ok_or_else(|| format_err(FMT, "missing data element"))
    }
}

fn numbers(ty: u32, d: &[u8], le: bool) -> Result<Vec<f64>> {
    macro_rules! conv {
        ($t:ty, $w:expr) => {
            d.chunks_exact($w)
                .map(|c| {
                    let a: [u8; $w] = c.try_into().unwrap();
                    (if le { <$t>::from_le_bytes(a) } else { <$t>::from_be_bytes(a) }) as f64
                })
                .collect()
        };
    }
    Ok(match ty {
        1 => conv!(i8, 1),
        2 => conv!(u8, 1),
        3 => conv!(i16, 2),
        4 => conv!(u16, 2),
        5 => conv!(i32, 4),
        6 => conv!(u32, 4),
        7 => conv!(f32, 4),
        9 => conv!(f64, 8),
        12 => conv!(i64, 8),
        13 => conv!(u64, 8),
        _ => return Err(format_err(FMT, format!("unsupported numeric data type {ty}"))),
    })
}

fn idx(v: f64) -> Result<usize> {
    if v >= 0.0 && v.fract() == 0.0 && v < 1e12 { Ok(v as usize) } else { Err(format_err(FMT, "invalid index or dimension")) }
}

fn inflate(data: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    flate2::read::ZlibDecoder::new(data).take(MAX_INFLATED + 1).read_to_end(&mut out).map_err(|e| format_err(FMT, format!("cannot decompress element: {e}")))?;
    if out.len() as u64 > MAX_INFLATED {
        return Err(format_err(FMT, "compressed element is too large"));
    }
    Ok(out)
}

fn parse_matrix(data: &[u8], le: bool, depth: usize) -> Result<(String, Value)> {
    if depth > MAX_DEPTH {
        return Err(format_err(FMT, "arrays nested too deeply"));
    }
    let mut c = Cur { b: data, pos: 0, le };
    let (t, fl) = c.expect()?;
    let flags = numbers(t, fl, le)?;
    let class = *flags.first().ok_or_else(|| format_err(FMT, "missing array flags"))? as u32 & 0xff;
    let (t, d) = c.expect()?;
    let dims: Vec<usize> = numbers(t, d, le)?.into_iter().map(idx).collect::<Result<_>>()?;
    let count = dims.iter().try_fold(1usize, |a, &b| a.checked_mul(b)).ok_or_else(|| format_err(FMT, "array too large"))?;
    let (_, nm) = c.expect()?;
    let name = String::from_utf8_lossy(nm).into_owned();
    let value = match class {
        1 => {
            if count > c.left() / 8 + 1 {
                return Err(format_err(FMT, "cell array larger than the file"));
            }
            let mut items = Vec::new();
            for _ in 0..count {
                let (t, d) = c.expect()?;
                items.push(if t == 14 { parse_matrix(d, le, depth + 1)?.1 } else { Value::Other });
            }
            Value::Cell { items }
        }
        2 => {
            let (t, l) = c.expect()?;
            let width = idx(*numbers(t, l, le)?.first().ok_or_else(|| format_err(FMT, "missing field name length"))?)?;
            let (_, names) = c.expect()?;
            if width == 0 {
                return Err(format_err(FMT, "invalid field name length"));
            }
            let names: Vec<String> = names.chunks_exact(width).map(|n| String::from_utf8_lossy(n).trim_end_matches('\0').to_string()).collect();
            if count.saturating_mul(names.len()) > c.left() / 8 + 1 {
                return Err(format_err(FMT, "struct larger than the file"));
            }
            let mut fields: Vec<(String, Vec<Value>)> = names.into_iter().map(|n| (n, Vec::new())).collect();
            for _ in 0..if fields.is_empty() { 0 } else { count } {
                for f in fields.iter_mut() {
                    let (t, d) = c.expect()?;
                    f.1.push(if t == 14 { parse_matrix(d, le, depth + 1)?.1 } else { Value::Other });
                }
            }
            Value::Struct { fields }
        }
        4 => {
            let (t, d) = c.expect()?;
            let chars: Vec<char> = match t {
                4 | 17 => numbers(4, d, le)?.into_iter().map(|v| char::from_u32(v as u32).unwrap_or('?')).collect(),
                _ => String::from_utf8_lossy(d).chars().collect(),
            };
            let r = dims.first().copied().unwrap_or(0);
            if r > chars.len() {
                return Err(format_err(FMT, "char array dimensions exceed its data"));
            }
            let cc = if r == 0 { 0 } else { chars.len() / r };
            let rows = (0..r).map(|i| (0..cc).filter_map(|j| chars.get(i + j * r)).collect::<String>()).map(|s| if r > 1 { s.trim_end().to_string() } else { s }).collect();
            Value::Char { rows }
        }
        5 => {
            let (t, ir) = c.expect()?;
            let ir = numbers(t, ir, le)?;
            let (t, jc) = c.expect()?;
            let jc = numbers(t, jc, le)?;
            let (t, pr) = c.expect()?;
            let pr = numbers(t, pr, le)?;
            let (rows, cols) = (dims.first().copied().unwrap_or(0), dims.get(1).copied().unwrap_or(1));
            if jc.len() != cols + 1 {
                return Err(format_err(FMT, "invalid sparse matrix"));
            }
            let mut entries = Vec::new();
            for col in 0..cols {
                let (a, b) = (idx(jc[col])?, idx(jc[col + 1])?);
                if a > b || b > ir.len() || b > pr.len() {
                    return Err(format_err(FMT, "invalid sparse matrix"));
                }
                for k in a..b {
                    let r = idx(ir[k])?;
                    if r >= rows {
                        return Err(format_err(FMT, "sparse row index out of range"));
                    }
                    entries.push((r, col, pr[k]));
                }
            }
            Value::Sparse { rows, cols, entries }
        }
        6..=15 => {
            let (t, d) = c.expect()?;
            let data = numbers(t, d, le)?;
            Value::Num { dims, data }
        }
        _ => Value::Other,
    };
    Ok((name, value))
}

fn parse_elements(data: &[u8], le: bool, out: &mut Vec<(String, Value)>, depth: usize) -> Result<()> {
    if depth > 2 {
        return Err(format_err(FMT, "compressed elements nested too deeply"));
    }
    let mut c = Cur { b: data, pos: 0, le };
    while let Some((t, d)) = c.element()? {
        match t {
            14 => out.push(parse_matrix(d, le, 0)?),
            15 => parse_elements(&inflate(d)?, le, out, depth + 1)?,
            _ => {}
        }
    }
    Ok(())
}

// ───────────────────────── conversion to the model ─────────────────────────

impl Value {
    fn field(&self, name: &str) -> Option<&Value> {
        match self {
            Value::Struct { fields } => fields.iter().find(|(n, _)| n == name).and_then(|(_, v)| v.first()),
            _ => None,
        }
    }
    fn text(&self) -> String {
        match self {
            Value::Char { rows } => rows.join(" "),
            Value::Cell { items } => items.iter().map(Value::text).find(|s| !s.is_empty()).unwrap_or_default(),
            _ => String::new(),
        }
    }
    /// A cell array of strings, or a char matrix with one string per row.
    fn strings(&self) -> Vec<String> {
        match self {
            Value::Cell { items } => items.iter().map(Value::text).collect(),
            Value::Char { rows } => rows.clone(),
            _ => Vec::new(),
        }
    }
    fn numbers(&self) -> Vec<f64> {
        match self {
            Value::Num { data, .. } => data.clone(),
            Value::Sparse { rows, cols, entries } => {
                if (*rows).max(*cols) > 100_000_000 {
                    return Vec::new();
                }
                let mut v = vec![0.0; (*rows).max(*cols)];
                for &(r, c, x) in entries {
                    if let Some(s) = v.get_mut(r.max(c)) {
                        *s = x;
                    }
                }
                v
            }
            _ => Vec::new(),
        }
    }
}

fn compartment_of(id: &str) -> Option<&str> {
    if let (Some(a), true) = (id.rfind('['), id.ends_with(']')) {
        return Some(&id[a + 1..id.len() - 1]).filter(|s| !s.is_empty());
    }
    id.rsplit_once('_').map(|(_, s)| s).filter(|s| !s.is_empty() && s.len() <= 3)
}

fn compartment_name(id: &str) -> &str {
    match id {
        "c" => "cytosol",
        "e" => "extracellular space",
        "p" => "periplasm",
        "m" => "mitochondria",
        "n" => "nucleus",
        "x" => "peroxisome",
        "r" => "endoplasmic reticulum",
        "l" => "lysosome",
        "g" => "golgi apparatus",
        "v" => "vacuole",
        _ => id,
    }
}

fn model_from(var: &str, m: &Value) -> Result<Pathway> {
    let get = |n: &str| m.field(n);
    let mets = get("mets").map(Value::strings).unwrap_or_default();
    let rxns = get("rxns").ok_or_else(|| format_err(FMT, "struct has no field 'rxns'"))?.strings();
    let s = get("S").ok_or_else(|| format_err(FMT, "struct has no field 'S'"))?;

    let id = ["modelID", "description", "modelName"]
        .iter()
        .filter_map(|k| get(k))
        .map(Value::text)
        .find(|t| !t.is_empty())
        .unwrap_or_else(|| var.to_string());
    let mut p = Pathway::new(id.clone(), get("modelName").map(Value::text).filter(|t| !t.is_empty()).unwrap_or(id));
    p.source = Format::Mat;

    // compartments: from `comps`/`compNames` if present, otherwise from the metabolite ids
    let comps = get("comps").map(Value::strings).unwrap_or_default();
    let comp_names = get("compNames").map(Value::strings).unwrap_or_default();
    for (i, c) in comps.iter().enumerate() {
        let name = comp_names.get(i).filter(|n| !n.is_empty()).cloned().unwrap_or_else(|| compartment_name(c).to_string());
        p.compartments.push(Compartment { id: c.clone(), name, size: None });
    }

    let names = get("metNames").map(Value::strings).unwrap_or_default();
    let formulas = get("metFormulas").map(Value::strings).unwrap_or_default();
    let charges = get("metCharges").or(get("metCharge")).map(Value::numbers).unwrap_or_default();
    let xref_fields = [
        ("metKEGGID", "kegg.compound"),
        ("metChEBIID", "chebi"),
        ("metHMDBID", "hmdb"),
        ("metPubChemID", "pubchem.compound"),
        ("metBiGGID", "bigg.metabolite"),
    ];
    let xref_cols: Vec<(&str, Vec<String>)> = xref_fields.iter().map(|(f, db)| (*db, get(f).map(Value::strings).unwrap_or_default())).collect();
    for (i, mid) in mets.iter().enumerate() {
        if mid.is_empty() {
            return Err(format_err(FMT, format!("metabolite {} has no id", i + 1)));
        }
        let mut e = Entity::new(mid, names.get(i).filter(|n| !n.is_empty()).cloned().unwrap_or_else(|| mid.clone()), EntityKind::Compound);
        e.formula = formulas.get(i).filter(|f| !f.is_empty()).cloned();
        e.charge = charges.get(i).filter(|c| c.is_finite()).map(|&c| c as i32);
        if let Some(c) = compartment_of(mid) {
            if p.compartment(c).is_none() {
                p.compartments.push(Compartment { id: c.to_string(), name: compartment_name(c).to_string(), size: None });
            }
            e.compartment = Some(c.to_string());
        }
        for (db, col) in &xref_cols {
            if let Some(v) = col.get(i) {
                e.xrefs.extend(v.split(';').map(str::trim).filter(|x| !x.is_empty()).map(|x| Xref::new(*db, x)));
            }
        }
        p.entities.push(e);
    }
    let mut seen = std::collections::HashSet::new();
    for g in get("genes").map(Value::strings).unwrap_or_default() {
        if !g.is_empty() && seen.insert(g.clone()) && p.entity(&g).is_none() {
            p.entities.push(Entity::new(&g, &g, EntityKind::Gene));
        }
    }

    let n = rxns.len();
    let lb = get("lb").map(Value::numbers).unwrap_or_default();
    let ub = get("ub").map(Value::numbers).unwrap_or_default();
    let obj = get("c").map(Value::numbers).unwrap_or_default();
    let rev = get("rev").map(Value::numbers).unwrap_or_default();
    let rnames = get("rxnNames").map(Value::strings).unwrap_or_default();
    let rules = get("grRules").map(Value::strings).unwrap_or_default();
    let subs = get("subSystems").map(Value::strings).unwrap_or_default();
    let ec = get("rxnECNumbers").map(Value::strings).unwrap_or_default();
    let kegg = get("rxnKEGGID").map(Value::strings).unwrap_or_default();

    // stoichiometric matrix: sparse or dense column-major
    let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    let (srows, scols) = match s {
        Value::Sparse { rows, cols: c, entries } => {
            for &(r, c, x) in entries {
                if c < n {
                    cols[c].push((r, x));
                }
            }
            (*rows, *c)
        }
        Value::Num { dims, data } => {
            let (r, c) = (dims.first().copied().unwrap_or(0), dims.get(1).copied().unwrap_or(1));
            for (k, &x) in data.iter().enumerate() {
                if x != 0.0 && r > 0 && k / r < n {
                    cols[k / r].push((k % r, x));
                }
            }
            (r, c)
        }
        _ => return Err(format_err(FMT, "field 'S' is not a matrix")),
    };
    if srows != mets.len() || scols != n {
        return Err(format_err(FMT, format!("S is {srows}×{scols} but there are {} metabolites and {n} reactions", mets.len())));
    }
    let maximize = !(get("osenseStr").map(Value::text).is_some_and(|t| t.to_lowercase().starts_with("min")) || get("osense").map(Value::numbers).and_then(|v| v.first().copied()) == Some(1.0));
    if !maximize {
        p.extra.insert("sbml_objective_sense".into(), "minimize".into());
    }

    for (j, rid) in rxns.iter().enumerate() {
        if rid.is_empty() {
            return Err(format_err(FMT, format!("reaction {} has no id", j + 1)));
        }
        let lo = lb.get(j).copied().filter(|v| v.is_finite());
        let hi = ub.get(j).copied().filter(|v| v.is_finite());
        let reversible = match lo {
            Some(l) => l < 0.0,
            None => rev.get(j).is_some_and(|&r| r != 0.0),
        };
        let mut r = Reaction::new(rid, reversible);
        r.name = rnames.get(j).filter(|t| !t.is_empty()).cloned().unwrap_or_else(|| rid.clone());
        r.lower_bound = lo;
        r.upper_bound = hi;
        r.objective = obj.get(j).copied().filter(|v| v.is_finite()).unwrap_or(0.0);
        r.gene_rule = rules.get(j).filter(|t| !t.is_empty()).cloned();
        if let Some(t) = subs.get(j).filter(|t| !t.is_empty()) {
            r.extra.insert("subsystem".into(), t.clone());
        }
        for (db, col) in [("ec-code", &ec), ("kegg.reaction", &kegg)] {
            if let Some(v) = col.get(j) {
                r.xrefs.extend(v.split(';').map(str::trim).filter(|x| !x.is_empty()).map(|x| Xref::new(db, x)));
            }
        }
        for &(row, x) in &cols[j] {
            let sr = StoichRef::new(&mets[row], x.abs());
            if x < 0.0 {
                r.reactants.push(sr);
            } else if x > 0.0 {
                r.products.push(sr);
            }
        }
        p.reactions.push(r);
    }
    Ok(p)
}

/// Parse the bytes of a MAT-file (level 5).
pub fn read_bytes(bytes: &[u8]) -> Result<Pathway> {
    if bytes.len() < 128 || !bytes.starts_with(b"MATLAB") {
        return Err(format_err(FMT, "not a MATLAB MAT-file"));
    }
    if bytes.starts_with(b"MATLAB 7.3") {
        return Err(format_err(FMT, "MAT-files of version 7.3 (HDF5) are not supported; save with -v7 or -v5"));
    }
    let le = match &bytes[126..128] {
        b"IM" => true,
        b"MI" => false,
        _ => return Err(format_err(FMT, "unknown byte order marker")),
    };
    let mut vars = Vec::new();
    parse_elements(&bytes[128..], le, &mut vars, 0)?;
    let (name, model) = vars
        .iter()
        .find(|(_, v)| v.field("rxns").is_some() && v.field("S").is_some())
        .ok_or_else(|| format_err(FMT, "no COBRA model (struct with 'rxns' and 'S') found"))?;
    model_from(name, model)
}

pub fn read_file(path: impl AsRef<Path>) -> Result<Pathway> {
    crate::read_bytes(&std::fs::read(path)?)
}
