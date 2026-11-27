//! Gene helpers: genes are linked to reactions through modifiers *and* through gene rules
//! (gene-protein-reaction associations such as `(g1 and g2) or g3`).

use crate::{Pathway, Reaction, Result};

/// Gene ids mentioned in a boolean gene rule.
pub fn rule_genes(rule: &str) -> Vec<String> {
    let mut v: Vec<String> = rule
        .split(|c: char| c.is_whitespace() || c == '(' || c == ')')
        .filter(|t| !t.is_empty())
        .filter(|t| !matches!(t.to_lowercase().as_str(), "and" | "or" | "not" | "&" | "|" | "&&" | "||" | "!"))
        .map(String::from)
        .collect();
    v.sort();
    v.dedup();
    v
}

/// Existing entities referenced by the reaction's gene rule.
pub fn reaction_genes(p: &Pathway, r: &Reaction) -> Vec<String> {
    r.gene_rule.as_deref().map(rule_genes).unwrap_or_default().into_iter().filter(|g| p.entity(g).is_some()).collect()
}

/// Reactions linked to a gene, either as modifier or through their gene rule.
pub fn dependent_reactions(p: &Pathway, gene: &str) -> Vec<String> {
    p.reactions
        .iter()
        .filter(|r| r.modifiers.iter().any(|m| m == gene) || r.gene_rule.as_deref().map(rule_genes).is_some_and(|v| v.iter().any(|g| g == gene)))
        .map(|r| r.id.clone())
        .collect()
}

/// Deletes the gene together with every reaction that is linked to it.
pub fn delete_gene_with_reactions(p: &mut Pathway, id: &str) -> Result<()> {
    for r in dependent_reactions(p, id) {
        p.remove_reaction(&r)?;
    }
    p.remove_entity(id, true).map(|_| ())
}
