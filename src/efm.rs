//! Elementary flux modes: the minimal steady-state flux patterns of a network (every other
//! steady-state flux is a non-negative combination of them).
//!
//! Method: reversible reactions are split into a forward and a backward column; the elementary
//! modes of the resulting irreversible system `S·v = 0, v ≥ 0` are found with the tableau
//! (double-description) algorithm using the combinatorial adjacency test. Boundary species are
//! not balanced. Reactions with bounds 0/0 (knock-outs) are left out.

use crate::Pathway;
use std::collections::BTreeMap;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct EfmOptions {
    pub max_modes: usize,
    pub max_seconds: f64,
}

impl Default for EfmOptions {
    fn default() -> Self {
        EfmOptions { max_modes: 100_000, max_seconds: 60.0 }
    }
}

pub struct EfmResult {
    /// Reaction ids (columns).
    pub reactions: Vec<String>,
    /// One flux vector (per reaction) for every mode, scaled so that the smallest non-zero flux is 1.
    pub modes: Vec<Vec<f64>>,
    /// Net conversion of boundary species of every mode.
    pub overall: Vec<Vec<(String, f64)>>,
    pub n_internal: usize,
    pub n_columns: usize,
    pub seconds: f64,
}

#[derive(Clone)]
struct Cand {
    flux: Vec<(u32, f64)>,
    res: Vec<f64>,
    sup: Vec<u64>,
}

fn subset(a: &[u64], b: &[u64]) -> bool {
    a.iter().zip(b).all(|(x, y)| x & !y == 0)
}

pub fn compute(p: &Pathway, opts: &EfmOptions) -> std::result::Result<EfmResult, String> {
    let t0 = Instant::now();
    let rx: Vec<_> = p.reactions.iter().filter(|r| !(r.lower_bound == Some(0.0) && r.upper_bound == Some(0.0))).collect();
    if rx.is_empty() {
        return Err("the network has no reactions".into());
    }
    // species rows
    let mut row_of: BTreeMap<&str, usize> = BTreeMap::new();
    let mut boundary: BTreeMap<&str, usize> = BTreeMap::new();
    for e in &p.entities {
        if e.boundary {
            let n = boundary.len();
            boundary.insert(&e.id, n);
        }
    }
    for r in &rx {
        for s in r.reactants.iter().chain(&r.products) {
            if !boundary.contains_key(s.entity.as_str()) && !row_of.contains_key(s.entity.as_str()) {
                let n = row_of.len();
                row_of.insert(&s.entity, n);
            }
        }
    }
    let m = row_of.len();
    // columns
    struct Col {
        rx: usize,
        sign: f64,
        twin: Option<usize>,
    }
    let mut cols: Vec<Col> = Vec::new();
    for (j, r) in rx.iter().enumerate() {
        let (lo, hi) = r.bounds(1000.0);
        if lo >= 0.0 {
            cols.push(Col { rx: j, sign: 1.0, twin: None });
        } else if hi <= 0.0 {
            cols.push(Col { rx: j, sign: -1.0, twin: None });
        } else {
            let n = cols.len();
            cols.push(Col { rx: j, sign: 1.0, twin: Some(n + 1) });
            cols.push(Col { rx: j, sign: -1.0, twin: Some(n) });
        }
    }
    let n = cols.len();
    let words = n.div_ceil(64);
    // stoichiometry per reaction (internal part) and boundary part
    let mut s_int: Vec<Vec<f64>> = vec![vec![0.0; m]; rx.len()];
    let mut s_ext: Vec<Vec<(usize, f64)>> = vec![Vec::new(); rx.len()];
    for (j, r) in rx.iter().enumerate() {
        for (list, sg) in [(&r.reactants, -1.0), (&r.products, 1.0)] {
            for s in list {
                if let Some(&i) = row_of.get(s.entity.as_str()) {
                    s_int[j][i] += sg * s.stoichiometry;
                } else if let Some(&b) = boundary.get(s.entity.as_str()) {
                    s_ext[j].push((b, sg * s.stoichiometry));
                }
            }
        }
    }
    let mut list: Vec<Cand> = cols
        .iter()
        .enumerate()
        .map(|(c, col)| {
            let mut sup = vec![0u64; words];
            sup[c / 64] |= 1 << (c % 64);
            Cand { flux: vec![(c as u32, 1.0)], res: s_int[col.rx].iter().map(|v| v * col.sign).collect(), sup }
        })
        .collect();
    let eps = 1e-9;
    let mut todo: Vec<usize> = (0..m).collect();
    while !todo.is_empty() {
        if t0.elapsed().as_secs_f64() > opts.max_seconds {
            return Err(format!("time limit of {:.0} s reached ({} intermediate modes)", opts.max_seconds, list.len()));
        }
        // pick the row that creates the fewest combinations
        let (bi, _) = todo
            .iter()
            .enumerate()
            .map(|(k, &i)| {
                let pos = list.iter().filter(|c| c.res[i] > eps).count();
                let neg = list.iter().filter(|c| c.res[i] < -eps).count();
                (k, pos * neg)
            })
            .min_by_key(|x| x.1)
            .unwrap();
        let i = todo.swap_remove(bi);
        let (mut zero, mut pos, mut neg) = (Vec::new(), Vec::new(), Vec::new());
        for (k, c) in list.iter().enumerate() {
            if c.res[i] > eps {
                pos.push(k);
            } else if c.res[i] < -eps {
                neg.push(k);
            } else {
                zero.push(k);
            }
        }
        let mut next: Vec<Cand> = zero.iter().map(|&k| list[k].clone()).collect();
        for (cnt, &a) in pos.iter().enumerate() {
            if cnt % 16 == 0 && t0.elapsed().as_secs_f64() > opts.max_seconds {
                return Err(format!("time limit of {:.0} s reached ({} intermediate modes)", opts.max_seconds, list.len()));
            }
            for &b in &neg {
                let u: Vec<u64> = list[a].sup.iter().zip(&list[b].sup).map(|(x, y)| x | y).collect();
                // adjacency: no other candidate may be contained in the union of both supports
                let ok = !list.iter().enumerate().any(|(k, c)| k != a && k != b && subset(&c.sup, &u));
                if !ok {
                    continue;
                }
                let (ca, cb) = (list[a].res[i], -list[b].res[i]);
                let mut flux: BTreeMap<u32, f64> = BTreeMap::new();
                for &(c, v) in &list[a].flux {
                    *flux.entry(c).or_default() += v * cb;
                }
                for &(c, v) in &list[b].flux {
                    *flux.entry(c).or_default() += v * ca;
                }
                let mx = flux.values().fold(0.0f64, |m, v| m.max(v.abs()));
                let flux: Vec<(u32, f64)> = flux.into_iter().map(|(c, v)| (c, v / mx)).collect();
                let mut res: Vec<f64> = list[a].res.iter().zip(&list[b].res).map(|(x, y)| (x * cb + y * ca) / mx).collect();
                res[i] = 0.0;
                for v in res.iter_mut() {
                    if v.abs() < eps {
                        *v = 0.0;
                    }
                }
                next.push(Cand { flux, res, sup: u.clone() });
                if next.len() > opts.max_modes * 4 {
                    return Err(format!("more than {} intermediate modes – the network is too large for this method", opts.max_modes * 4));
                }
            }
        }
        list = next;
    }
    // back to the original reactions; drop futile cycles of a split reversible reaction
    let mut modes: Vec<(Vec<f64>, usize)> = Vec::new();
    for c in &list {
        let mut v = vec![0.0f64; rx.len()];
        let mut futile = false;
        for &(col, f) in &c.flux {
            let col = &cols[col as usize];
            v[col.rx] += col.sign * f;
            if let Some(t) = col.twin {
                if c.flux.iter().any(|&(o, _)| o as usize == t) {
                    futile = true;
                }
            }
        }
        if futile {
            continue;
        }
        let min = v.iter().filter(|x| x.abs() > 1e-9).fold(f64::MAX, |m, x| m.min(x.abs()));
        if min == f64::MAX {
            continue;
        }
        for x in v.iter_mut() {
            *x /= min;
            if (*x - x.round()).abs() < 1e-6 {
                *x = x.round();
            }
            if x.abs() < 1e-9 {
                *x = 0.0;
            }
        }
        let size = v.iter().filter(|x| **x != 0.0).count();
        modes.push((v, size));
    }
    modes.sort_by(|a, b| a.1.cmp(&b.1).then_with(|| a.0.iter().zip(&b.0).map(|(x, y)| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal)).find(|o| o.is_ne()).unwrap_or(std::cmp::Ordering::Equal)));
    modes.dedup_by(|a, b| a.0 == b.0);
    if modes.len() > opts.max_modes {
        return Err(format!("more than {} elementary modes", opts.max_modes));
    }
    let bnames: Vec<&str> = {
        let mut v: Vec<(&&str, &usize)> = boundary.iter().collect();
        v.sort_by_key(|x| *x.1);
        v.into_iter().map(|x| *x.0).collect()
    };
    let overall = modes
        .iter()
        .map(|(v, _)| {
            let mut net = vec![0.0f64; bnames.len()];
            for (j, f) in v.iter().enumerate() {
                for &(b, c) in &s_ext[j] {
                    net[b] += c * f;
                }
            }
            net.iter().enumerate().filter(|(_, x)| x.abs() > 1e-9).map(|(b, x)| (bnames[b].to_string(), *x)).collect()
        })
        .collect();
    Ok(EfmResult {
        reactions: rx.iter().map(|r| r.id.clone()).collect(),
        modes: modes.into_iter().map(|m| m.0).collect(),
        overall,
        n_internal: m,
        n_columns: n,
        seconds: t0.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(p: &Pathway, res: &EfmResult) {
        let rx: Vec<_> = p.reactions.iter().filter(|r| r.id != "").collect();
        let _ = rx;
        // every mode is steady state and respects irreversibility
        for v in &res.modes {
            let mut bal: BTreeMap<&str, f64> = BTreeMap::new();
            for (j, id) in res.reactions.iter().enumerate() {
                let r = p.reactions.iter().find(|r| &r.id == id).unwrap();
                if !r.reversible {
                    assert!(v[j] >= -1e-9, "irreversible {id} runs backwards");
                }
                for (list, sg) in [(&r.reactants, -1.0), (&r.products, 1.0)] {
                    for s in list {
                        if !p.entity(&s.entity).unwrap().boundary {
                            *bal.entry(&s.entity).or_default() += sg * s.stoichiometry * v[j];
                        }
                    }
                }
            }
            assert!(bal.values().all(|x| x.abs() < 1e-6), "not steady: {bal:?}");
        }
        // elementarity: no support contains another one
        let sups: Vec<Vec<bool>> = res.modes.iter().map(|v| v.iter().map(|x| *x != 0.0).collect()).collect();
        for (i, a) in sups.iter().enumerate() {
            for (j, b) in sups.iter().enumerate() {
                if i != j {
                    assert!(!a.iter().zip(b).all(|(x, y)| !x || *y) || a == b && false, "mode {i} ⊆ mode {j}");
                }
            }
        }
    }

    #[test]
    fn branch_gives_two_modes() {
        let (p, _) = crate::metatool::parse("-ENZREV\n-ENZIRREV\nR1 R2 R3\n-METINT\nX\n-METEXT\nA B C\n-CAT\nR1 : A = X .\nR2 : X = B .\nR3 : X = C .\n", "t").unwrap();
        let r = compute(&p, &EfmOptions::default()).unwrap();
        assert_eq!(r.modes.len(), 2);
        check(&p, &r);
    }

    #[test]
    fn reversible_reactions_are_handled() {
        // A -> X <=> Y -> B, plus Y -> C : two modes, the cycle X<=>Y alone is not one
        let (p, _) = crate::metatool::parse("-ENZREV\nR2\n-ENZIRREV\nR1 R3 R4\n-METINT\nX Y\n-METEXT\nA B C\n-CAT\nR1 : A = X .\nR2 : X = Y .\nR3 : Y = B .\nR4 : Y = C .\n", "t").unwrap();
        let r = compute(&p, &EfmOptions::default()).unwrap();
        assert_eq!(r.modes.len(), 2);
        check(&p, &r);
    }

    #[test]
    fn metatool_example_modes_are_valid() {
        let (p, _) = crate::metatool::parse(include_str!("../tests/data/metatool_example.dat"), "e").unwrap();
        let r = compute(&p, &EfmOptions::default()).unwrap();
        assert!(r.modes.len() > 10, "{} modes", r.modes.len());
        check(&p, &r);
    }
}
