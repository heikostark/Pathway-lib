//! Reader and writer for [Metatool](https://pinguin.biologie.uni-jena.de/bioinformatik/networks/metatool/metatool5.1/metatool5.1.html) input files (`-ENZREV`, `-ENZIRREV`, `-METINT`, `-METEXT`, `-CAT`).
//!
//! * internal metabolites become entities, external ones entities with `boundary = true`;
//! * enzymes become reactions (reversible if listed under `-ENZREV`);
//! * a reaction name that equals a metabolite name keeps its text in `extra["metatool_name"]`.

use crate::{Entity, EntityKind, Error, Pathway, Reaction, Result, StoichRef};
use std::collections::{BTreeMap, BTreeSet};

/// Does the text look like a Metatool input file?
pub fn looks_like(text: &str) -> bool {
    // Line-based and allocation free: section keywords start a line (case-insensitive).
    let (mut cat, mut other) = (false, false);
    for line in text.lines() {
        let t = line.trim_start().as_bytes();
        let starts = |kw: &str| t.len() >= kw.len() && t[..kw.len()].eq_ignore_ascii_case(kw.as_bytes());
        if starts("-CAT") {
            cat = true;
        } else if starts("-METINT") || starts("-ENZIRREV") || starts("-ENZREV") {
            other = true;
        }
        if cat && other {
            return true;
        }
    }
    false
}

fn strip_comments(text: &str) -> String {
    // block comments (no nesting)
    let mut s = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(i) = rest.find("/*") {
        s.push_str(&rest[..i]);
        match rest[i + 2..].find("*/") {
            Some(j) => rest = &rest[i + 2 + j + 2..],
            None => {
                rest = "";
            }
        }
    }
    s.push_str(rest);
    s.lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .map(|l| l.split("//").next().unwrap_or(""))
        .collect::<Vec<_>>()
        .join("\n")
}

fn parse_number(t: &str) -> Option<f64> {
    if let Some((a, b)) = t.split_once('/') {
        let (a, b) = (a.parse::<f64>().ok()?, b.parse::<f64>().ok()?);
        return (b != 0.0).then(|| a / b);
    }
    t.parse::<f64>().ok()
}

fn parse_side(s: &str) -> std::result::Result<Vec<(String, f64)>, String> {
    let mut out = Vec::new();
    for term in s.split('+') {
        let t = term.trim();
        if t.is_empty() {
            continue;
        }
        let mut it = t.splitn(2, char::is_whitespace);
        let first = it.next().unwrap_or("");
        let rest = it.next().map(str::trim).unwrap_or("");
        match (parse_number(first), rest.is_empty()) {
            (Some(c), false) => out.push((rest.to_string(), c)),
            _ => out.push((t.to_string(), 1.0)),
        }
    }
    Ok(out)
}

/// Split the `-CAT` section at the full stops that end an equation (`" ."`).
fn equations(cat: &str) -> Vec<String> {
    let chars: Vec<char> = cat.chars().collect();
    let mut out = Vec::new();
    let mut cur = String::new();
    for (i, &c) in chars.iter().enumerate() {
        let ends = c == '.' && (i == 0 || chars[i - 1].is_whitespace()) && chars.get(i + 1).is_none_or(|n| n.is_whitespace());
        if ends {
            if !cur.trim().is_empty() {
                out.push(cur.trim().to_string());
            }
            cur.clear();
        } else {
            cur.push(c);
        }
    }
    if !cur.trim().is_empty() {
        out.push(cur.trim().to_string()); // last equation without a full stop
    }
    out
}

/// Parse a Metatool input file. The second value holds warnings.
pub fn parse(text: &str, name: &str) -> std::result::Result<(Pathway, Vec<String>), String> {
    let clean = strip_comments(text);
    let up = clean.to_uppercase();
    let keys = ["-ENZREV", "-ENZIRREV", "-METINT", "-METEXT", "-CAT"];
    let mut pos: Vec<(usize, usize)> = Vec::new(); // (start of keyword, key index)
    for (k, key) in keys.iter().enumerate() {
        if let Some(i) = up.find(key) {
            pos.push((i, k));
        }
    }
    pos.sort();
    let mut sec: [String; 5] = Default::default();
    for (n, &(i, k)) in pos.iter().enumerate() {
        let end = pos.get(n + 1).map(|p| p.0).unwrap_or(clean.len());
        sec[k] = clean[i + keys[k].len()..end].to_string();
    }
    if sec[4].trim().is_empty() {
        return Err("no -CAT section (reaction equations) found".into());
    }
    let list = |s: &str| -> Vec<String> { s.split_whitespace().map(str::to_string).collect() };
    let (rev, irrev, int, ext) = (list(&sec[0]), list(&sec[1]), list(&sec[2]), list(&sec[3]));
    let mut warnings = Vec::new();

    let mut p = Pathway::new(name, name);
    let mut known: BTreeSet<String> = BTreeSet::new();
    for (names, external) in [(&int, false), (&ext, true)] {
        for m in names {
            if !known.insert(m.clone()) {
                warnings.push(format!("metabolite {m} is declared more than once"));
                continue;
            }
            let mut e = Entity::new(m.clone(), m.clone(), EntityKind::Compound);
            e.boundary = external;
            p.entities.push(e);
        }
    }
    let rev_set: BTreeSet<&String> = rev.iter().collect();
    let irrev_set: BTreeSet<&String> = irrev.iter().collect();
    let mut seen_r: BTreeSet<String> = BTreeSet::new();
    for eq in equations(&sec[4]) {
        let Some((rname, body)) = eq.split_once(':') else {
            return Err(format!("equation without ':' after the reaction name: {eq}"));
        };
        let rname = rname.trim().to_string();
        if rname.is_empty() {
            return Err(format!("equation without a reaction name: {eq}"));
        }
        if !seen_r.insert(rname.clone()) {
            return Err(format!("reaction {rname} occurs twice in -CAT"));
        }
        let (lhs, rhs) = body.split_once("<=>").or_else(|| body.split_once("->")).or_else(|| body.split_once('=')).ok_or_else(|| format!("reaction {rname}: no '=' between the two sides"))?;
        let reversible = if rev_set.contains(&rname) {
            true
        } else {
            if !irrev_set.contains(&rname) {
                warnings.push(format!("reaction {rname} is neither in -ENZREV nor in -ENZIRREV; treated as irreversible"));
            }
            false
        };
        let id = if known.contains(&rname) { format!("{rname}_rxn") } else { rname.clone() };
        let mut r = Reaction::new(id.clone(), reversible);
        r.name = rname.clone();
        if id != rname {
            r.extra.insert("metatool_name".into(), rname.clone());
        }
        for (side, is_left) in [(lhs, true), (rhs, false)] {
            for (m, c) in parse_side(side)? {
                if known.insert(m.clone()) {
                    warnings.push(format!("metabolite {m} is used in {rname} but not declared; added as external"));
                    let mut e = Entity::new(m.clone(), m.clone(), EntityKind::Compound);
                    e.boundary = true;
                    p.entities.push(e);
                }
                let list = if is_left { &mut r.reactants } else { &mut r.products };
                match list.iter_mut().find(|s| s.entity == m) {
                    Some(s) => s.stoichiometry += c,
                    None => list.push(StoichRef::new(m, c)),
                }
            }
        }
        p.reactions.push(r);
    }
    for n in rev.iter().chain(irrev.iter()) {
        if !seen_r.contains(n) {
            warnings.push(format!("enzyme {n} is declared but has no equation in -CAT"));
        }
    }
    if let Err(e) = p.validate() {
        warnings.push(format!("validation: {e}"));
    }
    Ok((p, warnings))
}

fn token(raw: &str, used: &mut BTreeSet<String>) -> String {
    let mut s: String = raw.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    if s.is_empty() || s.starts_with(|c: char| c.is_ascii_digit()) {
        s.insert(0, '_');
    }
    let base = s.clone();
    let mut n = 2;
    while !used.insert(s.clone()) {
        s = format!("{base}_{n}");
        n += 1;
    }
    s
}

fn coeff(c: f64) -> String {
    let c = c.abs();
    if (c - 1.0).abs() < 1e-9 {
        return String::new();
    }
    if (c - c.round()).abs() < 1e-9 {
        return format!("{} ", c.round() as i64);
    }
    for q in 2..=12 {
        let p = c * q as f64;
        if (p - p.round()).abs() < 1e-9 {
            return format!("{}/{} ", p.round() as i64, q);
        }
    }
    format!("{} ", c)
}

fn wrap(names: &[String], out: &mut String) {
    let mut line = 0;
    for n in names {
        if line + n.len() + 1 > 78 && line > 0 {
            out.push('\n');
            line = 0;
        }
        if line > 0 {
            out.push(' ');
            line += 1;
        }
        out.push_str(n);
        line += n.len();
    }
    out.push('\n');
}

/// Write a Metatool input file. The second value holds warnings (lost information).
pub fn write(p: &Pathway) -> std::result::Result<(String, Vec<String>), String> {
    let mut warnings = Vec::new();
    // reactions: the effective direction follows the bounds
    struct Rx<'a> {
        name: String,
        rev: bool,
        left: Vec<(String, f64)>,
        right: Vec<(String, f64)>,
        r: &'a Reaction,
    }
    let mut rxs: Vec<Rx> = Vec::new();
    let mut rnames: BTreeSet<String> = BTreeSet::new();
    for r in &p.reactions {
        let (lo, hi) = r.bounds(1000.0);
        if r.lower_bound == Some(0.0) && r.upper_bound == Some(0.0) {
            warnings.push(format!("reaction {} is blocked (bounds 0/0) and was not written", r.id));
            continue;
        }
        let want = r.extra.get("metatool_name").cloned().unwrap_or_else(|| r.id.clone());
        let name = token(&want, &mut rnames);
        let mut left: Vec<(String, f64)> = r.reactants.iter().map(|s| (s.entity.clone(), s.stoichiometry)).collect();
        let mut right: Vec<(String, f64)> = r.products.iter().map(|s| (s.entity.clone(), s.stoichiometry)).collect();
        let rev = lo < 0.0 && hi > 0.0;
        if hi <= 0.0 && lo < 0.0 {
            std::mem::swap(&mut left, &mut right); // runs backwards only
        }
        rxs.push(Rx { name, rev, left, right, r });
    }
    // metabolites
    let referenced: BTreeSet<&str> = rxs.iter().flat_map(|x| x.left.iter().chain(x.right.iter()).map(|s| s.0.as_str())).collect();
    let mut mnames: BTreeMap<String, String> = BTreeMap::new();
    let mut mused = BTreeSet::new();
    let (mut int, mut ext): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    for e in &p.entities {
        if !referenced.contains(e.id.as_str()) {
            continue;
        }
        let n = token(&e.id, &mut mused);
        mnames.insert(e.id.clone(), n.clone());
        if e.boundary {
            ext.push(n);
        } else {
            int.push(n);
        }
    }
    for x in &rxs {
        for s in x.left.iter().chain(x.right.iter()) {
            if !mnames.contains_key(&s.0) {
                return Err(format!("reaction {} uses the unknown entity {}", x.r.id, s.0));
            }
        }
    }
    // Metatool needs a metabolite on both sides: add an external one for open reactions
    for x in rxs.iter_mut() {
        for left_side in [true, false] {
            let side = if left_side { &mut x.left } else { &mut x.right };
            if side.is_empty() {
                let n = token(&format!("X_{}", x.name), &mut mused);
                warnings.push(format!("reaction {} has no {}: external metabolite {n} added", x.r.id, if left_side { "substrate" } else { "product" }));
                ext.push(n.clone());
                mnames.insert(format!("\u{1}{n}"), n.clone());
                side.push((format!("\u{1}{n}"), 1.0));
            }
        }
    }
    let rev_names: Vec<String> = rxs.iter().filter(|x| x.rev).map(|x| x.name.clone()).collect();
    let irrev_names: Vec<String> = rxs.iter().filter(|x| !x.rev).map(|x| x.name.clone()).collect();
    let mut out = String::new();
    out.push_str(&format!("# Metatool input file — {}\n# written by Pathway Studio\n\n", p.name));
    out.push_str("-ENZREV\n");
    wrap(&rev_names, &mut out);
    out.push_str("\n-ENZIRREV\n");
    wrap(&irrev_names, &mut out);
    out.push_str("\n-METINT\n");
    wrap(&int, &mut out);
    out.push_str("\n-METEXT\n");
    wrap(&ext, &mut out);
    out.push_str("\n-CAT\n");
    let width = rxs.iter().map(|x| x.name.len()).max().unwrap_or(1);
    let side = |v: &[(String, f64)]| -> String { v.iter().map(|(m, c)| format!("{}{}", coeff(*c), mnames[m])).collect::<Vec<_>>().join(" + ") };
    for x in &rxs {
        out.push_str(&format!("{:<w$} : {} = {} .\n", x.name, side(&x.left), side(&x.right), w = width));
    }
    Ok((out, warnings))
}

#[cfg(test)]
mod tests {
    use super::*;
    const EXAMPLE: &str = include_str!("../tests/data/metatool_example.dat");

    #[test]
    fn reads_the_metatool_example() {
        assert!(looks_like(EXAMPLE));
        let (p, w) = parse(EXAMPLE, "example").unwrap();
        assert_eq!(p.reactions.len(), 24);
        assert_eq!(p.entities.len(), 16 + 16);
        assert_eq!(p.entities.iter().filter(|e| e.boundary).count(), 16);
        let pyk = p.reactions.iter().find(|r| r.id == "Pyk").unwrap();
        assert!(!pyk.reversible && pyk.reactants.len() == 2 && pyk.products.len() == 2);
        assert!(p.reactions.iter().find(|r| r.id == "Eno").unwrap().reversible);
        // "Fum" is both an enzyme and a metabolite
        assert!(p.reactions.iter().any(|r| r.id == "Fum_rxn" && r.extra["metatool_name"] == "Fum"));
        assert!(w.iter().all(|m| !m.contains("twice")), "{w:?}");
    }

    #[test]
    fn write_and_read_back() {
        let (p, _) = parse(EXAMPLE, "example").unwrap();
        let (txt, warn) = write(&p).unwrap();
        assert!(warn.is_empty(), "{warn:?}");
        let (q, _) = parse(&txt, "again").unwrap();
        assert_eq!((q.reactions.len(), q.entities.len()), (p.reactions.len(), p.entities.len()));
        for (a, b) in p.reactions.iter().zip(&q.reactions) {
            assert_eq!(a.reversible, b.reversible);
            assert_eq!(a.reactants.len(), b.reactants.len());
        }
        assert!(txt.lines().any(|l| l.starts_with("Fum ") && l.contains(": Fum = Mal .")), "{txt}");
    }

    #[test]
    fn coefficients_comments_and_fractions() {
        let t = "# c\n-ENZREV\nA\n-ENZIRREV\nB // x\n-METINT\nm /* y */ n\n-METEXT\ne\n-CAT\nA : 2 m + e = 0.5 n .\nB : 2/3 n = e .\n";
        let (p, _) = parse(t, "t").unwrap();
        assert_eq!(p.reactions[0].reactants[0].stoichiometry, 2.0);
        assert_eq!(p.reactions[0].products[0].stoichiometry, 0.5);
        assert!((p.reactions[1].reactants[0].stoichiometry - 2.0 / 3.0).abs() < 1e-12);
        let (txt, _) = write(&p).unwrap();
        assert!(txt.contains("2/3 n"), "{txt}");
    }
}

fn err(msg: String) -> Error {
    Error::Format { format: "Metatool", msg }
}

/// Read a Metatool input file; warnings are stored in `extra["metatool_warnings"]`.
pub fn read_str(text: &str) -> Result<Pathway> {
    let (mut p, w) = parse(text, "metatool").map_err(err)?;
    if !w.is_empty() {
        p.extra.insert("metatool_warnings".into(), w.join("; "));
    }
    Ok(p)
}

/// Write a Metatool input file (warnings about lost information are dropped, use [`write()`] to see them).
pub fn write_string(p: &Pathway) -> Result<String> {
    write(p).map(|(t, _)| t).map_err(err)
}
