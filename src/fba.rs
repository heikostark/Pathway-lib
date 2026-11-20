//! Flux balance analysis (FBA), flux variability analysis (FVA) and knock-out scans.
//!
//! The linear programs are solved with `good_lp` (pure-Rust `microlp` backend).

use crate::error::{Error, Result};
use crate::model::Pathway;
use crate::stoich::StoichMatrix;
use good_lp::{Expression, ProblemVariables, ResolutionError, Solution, SolverModel, microlp, variable};
use std::collections::BTreeMap;

/// Options for the LP.
#[derive(Debug, Clone)]
pub struct FbaOptions {
    /// Bound used for unbounded fluxes (default 1000).
    pub default_bound: f64,
    /// Override the objective sense (`true` = maximise); `None` reads `sbml_objective_sense`.
    pub maximize: Option<bool>,
    /// Clamp all flux bounds to `[-cap, cap]` before solving. Models with huge "unbounded"
    /// values (e.g. ±999999 in BiGG exports) can make the pure-Rust simplex report a false
    /// `infeasible`; a cap such as `1e5` avoids that but may change the optimum if the cap is
    /// actually reached. Default: `None` (use the bounds as given).
    pub bound_cap: Option<f64>,
}

impl Default for FbaOptions {
    fn default() -> Self {
        FbaOptions { default_bound: 1000.0, maximize: None, bound_cap: None }
    }
}

#[derive(Debug, Clone)]
pub struct FbaResult {
    pub objective: f64,
    pub fluxes: BTreeMap<String, f64>,
}

fn maximize(p: &Pathway, o: &FbaOptions) -> bool {
    o.maximize
        .unwrap_or_else(|| p.extra.get("sbml_objective_sense").map(|s| s != "minimize").unwrap_or(true))
}

/// Extra restriction used by FVA: objective value must stay above/below a limit.
struct ObjectiveLimit {
    /// Coefficients of the original (biological) objective.
    coeffs: Vec<f64>,
    maximize: bool,
    value: f64,
}

/// Solve `opt c·v` s.t. `S v = 0`, `lb ≤ v ≤ ub`, with a custom linear objective.
fn solve(
    p: &Pathway,
    opts: &FbaOptions,
    coeffs: &[f64],
    maximise: bool,
    limit: Option<ObjectiveLimit>,
) -> Result<FbaResult> {
    let s = StoichMatrix::from_pathway(p);
    let mut vars = ProblemVariables::new();
    let v: Vec<_> = p
        .reactions
        .iter()
        .map(|r| {
            let (mut lb, mut ub) = r.bounds(opts.default_bound);
            if let Some(cap) = opts.bound_cap {
                lb = lb.clamp(-cap, cap);
                ub = ub.clamp(-cap, cap);
            }
            vars.add(variable().min(lb).max(ub))
        })
        .collect();
    let objective: Expression = coeffs.iter().zip(&v).map(|(&c, &x)| c * x).sum();
    let mut model = if maximise {
        vars.maximise(objective).using(microlp)
    } else {
        vars.minimise(objective).using(microlp)
    };

    // mass balance: one equality per non-boundary species
    let mut rows: Vec<Expression> = vec![Expression::from(0.0); s.species.len()];
    for (&val, (i, j)) in s.matrix.iter() {
        rows[i] += val * v[j];
    }
    let mut has_terms = vec![false; s.species.len()];
    for (_, (i, _)) in s.matrix.iter() {
        has_terms[i] = true;
    }
    for (row, used) in rows.into_iter().zip(has_terms) {
        if used {
            model = model.with(row.eq(0.0));
        }
    }
    if let Some(l) = limit {
        let obj_expr: Expression = l.coeffs.iter().zip(&v).map(|(&c, &x)| c * x).sum();
        model = if l.maximize { model.with(obj_expr.geq(l.value)) } else { model.with(obj_expr.leq(l.value)) };
    }

    let sol = model.solve().map_err(|e| match e {
        ResolutionError::Infeasible => Error::Solver(
            "model is infeasible (for models with very large bounds this can also be a numerical \
             failure of the solver: try FbaOptions::bound_cap)"
                .into(),
        ),
        ResolutionError::Unbounded => Error::Solver("model is unbounded".into()),
        other => Error::Solver(other.to_string()),
    })?;
    let fluxes: BTreeMap<String, f64> =
        p.reactions.iter().zip(&v).map(|(r, &x)| (r.id.clone(), clean(sol.value(x)))).collect();
    let objective = coeffs.iter().zip(&p.reactions).map(|(c, r)| c * fluxes[&r.id]).sum();
    Ok(FbaResult { objective, fluxes })
}

fn clean(x: f64) -> f64 {
    if x.abs() < 1e-9 { 0.0 } else { x }
}

/// Classic FBA: optimise the objective defined by `Reaction::objective`.
pub fn fba(p: &Pathway, opts: &FbaOptions) -> Result<FbaResult> {
    let coeffs: Vec<f64> = p.reactions.iter().map(|r| r.objective).collect();
    if coeffs.iter().all(|&c| c == 0.0) {
        return Err(Error::Invalid("no objective reaction set (see Pathway::set_objective)".into()));
    }
    solve(p, opts, &coeffs, maximize(p, opts), None)
}

/// Flux variability analysis: `(min, max)` flux of every reaction while keeping the objective at
/// least `fraction_of_optimum` of its optimal value (e.g. `1.0` for the strict optimum).
pub fn fva(p: &Pathway, opts: &FbaOptions, fraction_of_optimum: f64) -> Result<BTreeMap<String, (f64, f64)>> {
    let best = fba(p, opts)?;
    let sense = maximize(p, opts);
    let coeffs: Vec<f64> = p.reactions.iter().map(|r| r.objective).collect();
    // small tolerance: the optimum itself must stay feasible despite solver round-off
    let tol = 1e-7 * best.objective.abs().max(1.0);
    let limit_value = best.objective * fraction_of_optimum + if sense { -tol } else { tol };
    let mut out = BTreeMap::new();
    for (j, r) in p.reactions.iter().enumerate() {
        let mut unit = vec![0.0; p.reactions.len()];
        unit[j] = 1.0;
        let mut range = [0.0; 2];
        for (k, maximise) in [false, true].into_iter().enumerate() {
            let limit = ObjectiveLimit { coeffs: coeffs.clone(), maximize: sense, value: limit_value };
            range[k] = solve(p, opts, &unit, maximise, Some(limit))?.objective;
        }
        out.insert(r.id.clone(), (clean(range[0]), clean(range[1])));
    }
    Ok(out)
}

/// Knock out each reaction in turn and report the resulting objective value
/// (`None` if the knock-out model is infeasible).
pub fn single_reaction_knockouts(p: &Pathway, opts: &FbaOptions) -> Result<BTreeMap<String, Option<f64>>> {
    let mut out = BTreeMap::new();
    for r in &p.reactions {
        let mut q = p.clone();
        q.knockout_reaction(&r.id)?;
        out.insert(r.id.clone(), fba(&q, opts).ok().map(|x| x.objective));
    }
    Ok(out)
}

/// Knock out each gene entity (see [`Pathway::knockout_gene`]) and report the objective value.
pub fn single_gene_knockouts(p: &Pathway, opts: &FbaOptions) -> Result<BTreeMap<String, Option<f64>>> {
    let mut out = BTreeMap::new();
    for e in p.entities.iter().filter(|e| e.kind == crate::model::EntityKind::Gene) {
        let mut q = p.clone();
        q.knockout_gene(&e.id)?;
        out.insert(e.id.clone(), fba(&q, opts).ok().map(|x| x.objective));
    }
    Ok(out)
}

/// Reactions whose knock-out reduces the objective below `threshold × wild-type` (or makes the
/// model infeasible).
pub fn essential_reactions(p: &Pathway, opts: &FbaOptions, threshold: f64) -> Result<Vec<String>> {
    let wt = fba(p, opts)?.objective;
    Ok(single_reaction_knockouts(p, opts)?
        .into_iter()
        .filter(|(_, v)| v.is_none_or(|x| x.abs() < threshold * wt.abs()))
        .map(|(k, _)| k)
        .collect())
}
