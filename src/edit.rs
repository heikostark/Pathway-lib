//! Functions that modify a [`Pathway`] while keeping all references consistent.

use crate::error::{Error, Result};
use crate::model::*;
use std::collections::HashSet;

impl Pathway {
    // ── entities ──────────────────────────────────────────────

    /// Add an entity; fails on duplicate ids or an unknown compartment.
    pub fn add_entity(&mut self, entity: Entity) -> Result<()> {
        if self.id_in_use(&entity.id) {
            return Err(Error::DuplicateId(entity.id));
        }
        if let Some(c) = &entity.compartment {
            if self.compartment(c).is_none() {
                return Err(Error::UnknownCompartment(c.clone()));
            }
        }
        self.entities.push(entity);
        Ok(())
    }

    /// Remove an entity. Reactions that used it as reactant/product are removed as well when
    /// `cascade` is true, otherwise the call fails if the entity is still a participant.
    /// Modifier, component and relation references are always dropped.
    pub fn remove_entity(&mut self, id: &str, cascade: bool) -> Result<Entity> {
        let pos = self
            .entities
            .iter()
            .position(|e| e.id == id)
            .ok_or_else(|| Error::UnknownEntity(id.into()))?;
        let used: Vec<String> = self
            .reactions
            .iter()
            .filter(|r| r.reactants.iter().chain(&r.products).any(|s| s.entity == id))
            .map(|r| r.id.clone())
            .collect();
        if !used.is_empty() && !cascade {
            return Err(Error::Invalid(format!(
                "entity '{id}' is still used by reaction(s): {}",
                used.join(", ")
            )));
        }
        self.reactions.retain(|r| !used.contains(&r.id));
        for r in &mut self.reactions {
            r.modifiers.retain(|m| m != id);
        }
        for e in &mut self.entities {
            e.components.retain(|c| c != id);
        }
        self.relations.retain(|rel| rel.from != id && rel.to != id);
        Ok(self.entities.remove(pos))
    }

    /// Change the id of an entity and update every reference to it (also in gene rules).
    pub fn rename_entity(&mut self, old: &str, new: &str) -> Result<()> {
        if self.entity(old).is_none() {
            return Err(Error::UnknownEntity(old.into()));
        }
        if old == new {
            return Ok(());
        }
        if self.id_in_use(new) {
            return Err(Error::DuplicateId(new.into()));
        }
        for e in &mut self.entities {
            if e.id == old {
                e.id = new.into();
            }
            for c in &mut e.components {
                if c == old {
                    *c = new.into();
                }
            }
        }
        for r in &mut self.reactions {
            for s in r.reactants.iter_mut().chain(r.products.iter_mut()) {
                if s.entity == old {
                    s.entity = new.into();
                }
            }
            for m in &mut r.modifiers {
                if m == old {
                    *m = new.into();
                }
            }
            if let Some(rule) = &r.gene_rule {
                r.gene_rule = Some(rename_in_rule(rule, old, new));
            }
        }
        for rel in &mut self.relations {
            if rel.from == old {
                rel.from = new.into();
            }
            if rel.to == old {
                rel.to = new.into();
            }
        }
        Ok(())
    }

    pub fn set_compartment(&mut self, entity: &str, compartment: Option<&str>) -> Result<()> {
        if let Some(c) = compartment {
            if self.compartment(c).is_none() {
                return Err(Error::UnknownCompartment(c.into()));
            }
        }
        let e = self.entity_mut(entity).ok_or_else(|| Error::UnknownEntity(entity.into()))?;
        e.compartment = compartment.map(str::to_string);
        Ok(())
    }

    pub fn add_compartment(&mut self, c: Compartment) -> Result<()> {
        if self.id_in_use(&c.id) {
            return Err(Error::DuplicateId(c.id));
        }
        self.compartments.push(c);
        Ok(())
    }

    // ── reactions ─────────────────────────────────────────────

    /// Add a reaction; all referenced entities must exist.
    pub fn add_reaction(&mut self, r: Reaction) -> Result<()> {
        if self.id_in_use(&r.id) {
            return Err(Error::DuplicateId(r.id));
        }
        for id in r
            .reactants
            .iter()
            .chain(&r.products)
            .map(|s| &s.entity)
            .chain(&r.modifiers)
        {
            if self.entity(id).is_none() {
                return Err(Error::UnknownEntity(id.clone()));
            }
        }
        self.reactions.push(r);
        Ok(())
    }

    pub fn remove_reaction(&mut self, id: &str) -> Result<Reaction> {
        let pos = self
            .reactions
            .iter()
            .position(|r| r.id == id)
            .ok_or_else(|| Error::UnknownReaction(id.into()))?;
        Ok(self.reactions.remove(pos))
    }

    pub fn rename_reaction(&mut self, old: &str, new: &str) -> Result<()> {
        if self.reaction(old).is_none() {
            return Err(Error::UnknownReaction(old.into()));
        }
        if old != new && self.id_in_use(new) {
            return Err(Error::DuplicateId(new.into()));
        }
        self.reaction_mut(old).unwrap().id = new.into();
        Ok(())
    }

    /// Set (or add) the stoichiometric coefficient of `entity` on the given side.
    /// A coefficient of `0` removes the participant.
    pub fn set_stoichiometry(&mut self, reaction: &str, entity: &str, coefficient: f64, product: bool) -> Result<()> {
        if self.entity(entity).is_none() {
            return Err(Error::UnknownEntity(entity.into()));
        }
        if coefficient < 0.0 || !coefficient.is_finite() {
            return Err(Error::Invalid("stoichiometry must be a finite, non-negative number".into()));
        }
        let r = self.reaction_mut(reaction).ok_or_else(|| Error::UnknownReaction(reaction.into()))?;
        let list = if product { &mut r.products } else { &mut r.reactants };
        match list.iter().position(|s| s.entity == entity) {
            Some(i) if coefficient == 0.0 => {
                list.remove(i);
            }
            Some(i) => list[i].stoichiometry = coefficient,
            None if coefficient > 0.0 => list.push(StoichRef::new(entity, coefficient)),
            None => {}
        }
        Ok(())
    }

    pub fn add_modifier(&mut self, reaction: &str, entity: &str) -> Result<()> {
        if self.entity(entity).is_none() {
            return Err(Error::UnknownEntity(entity.into()));
        }
        let r = self.reaction_mut(reaction).ok_or_else(|| Error::UnknownReaction(reaction.into()))?;
        if !r.modifiers.iter().any(|m| m == entity) {
            r.modifiers.push(entity.into());
        }
        Ok(())
    }

    pub fn remove_modifier(&mut self, reaction: &str, entity: &str) -> Result<()> {
        let r = self.reaction_mut(reaction).ok_or_else(|| Error::UnknownReaction(reaction.into()))?;
        r.modifiers.retain(|m| m != entity);
        Ok(())
    }

    /// Exchange substrates and products; flux bounds are mirrored.
    pub fn reverse_reaction(&mut self, id: &str) -> Result<()> {
        let r = self.reaction_mut(id).ok_or_else(|| Error::UnknownReaction(id.into()))?;
        std::mem::swap(&mut r.reactants, &mut r.products);
        let (lb, ub) = (r.lower_bound, r.upper_bound);
        r.lower_bound = ub.map(|v| -v);
        r.upper_bound = lb.map(|v| -v);
        Ok(())
    }

    pub fn set_reversible(&mut self, id: &str, reversible: bool) -> Result<()> {
        self.reaction_mut(id).ok_or_else(|| Error::UnknownReaction(id.into()))?.reversible = reversible;
        Ok(())
    }

    pub fn set_bounds(&mut self, id: &str, lower: Option<f64>, upper: Option<f64>) -> Result<()> {
        if let (Some(l), Some(u)) = (lower, upper) {
            if l > u {
                return Err(Error::Invalid(format!("lower bound {l} exceeds upper bound {u}")));
            }
        }
        let r = self.reaction_mut(id).ok_or_else(|| Error::UnknownReaction(id.into()))?;
        r.lower_bound = lower;
        r.upper_bound = upper;
        Ok(())
    }

    pub fn set_objective(&mut self, reaction: &str) -> Result<()> {
        if self.reaction(reaction).is_none() {
            return Err(Error::UnknownReaction(reaction.into()));
        }
        for r in &mut self.reactions {
            r.objective = if r.id == reaction { 1.0 } else { 0.0 };
        }
        Ok(())
    }

    /// Split a reversible reaction into a forward (`<id>_fwd`) and a reverse (`<id>_rev`) reaction.
    pub fn split_reversible(&mut self, id: &str) -> Result<(String, String)> {
        let r = self.reaction(id).ok_or_else(|| Error::UnknownReaction(id.into()))?.clone();
        if !r.reversible {
            return Err(Error::Invalid(format!("reaction '{id}' is not reversible")));
        }
        let (fid, rid) = (format!("{id}_fwd"), format!("{id}_rev"));
        for n in [&fid, &rid] {
            if self.id_in_use(n) {
                return Err(Error::DuplicateId(n.clone()));
            }
        }
        let mut fwd = r.clone();
        fwd.id = fid.clone();
        fwd.reversible = false;
        fwd.lower_bound = Some(0.0);
        fwd.upper_bound = r.upper_bound;
        let mut rev = r.clone();
        rev.id = rid.clone();
        rev.reversible = false;
        rev.reactants = r.products.clone();
        rev.products = r.reactants.clone();
        rev.lower_bound = Some(0.0);
        rev.upper_bound = r.lower_bound.map(|v| -v);
        rev.objective = 0.0;
        let pos = self.reactions.iter().position(|x| x.id == id).unwrap();
        self.reactions.splice(pos..=pos, [fwd, rev]);
        Ok((fid, rid))
    }

    // ── knock-outs ────────────────────────────────────────────

    /// Block a reaction by forcing both flux bounds to zero.
    pub fn knockout_reaction(&mut self, id: &str) -> Result<()> {
        self.set_bounds(id, Some(0.0), Some(0.0))
    }

    /// Knock out a gene: every reaction whose gene rule evaluates to false without this gene is
    /// blocked. Reactions that have the gene only as a modifier (no gene rule) are blocked too.
    /// Returns the ids of the blocked reactions.
    pub fn knockout_gene(&mut self, gene: &str) -> Result<Vec<String>> {
        if self.entity(gene).is_none() {
            return Err(Error::UnknownEntity(gene.into()));
        }
        let mut blocked = Vec::new();
        for r in &mut self.reactions {
            let dead = match &r.gene_rule {
                Some(rule) => eval_rule(rule, &|g| g != gene) == Some(false),
                None => r.modifiers.len() == 1 && r.modifiers[0] == gene,
            };
            if dead {
                r.lower_bound = Some(0.0);
                r.upper_bound = Some(0.0);
                blocked.push(r.id.clone());
            }
        }
        Ok(blocked)
    }

    // ── structural clean-up / combination ─────────────────────

    /// Remove entities that take part in no reaction, relation or complex. Returns removed ids.
    pub fn remove_orphans(&mut self) -> Vec<String> {
        let mut keep: HashSet<&str> = HashSet::new();
        for r in &self.reactions {
            keep.extend(r.reactants.iter().chain(&r.products).map(|s| s.entity.as_str()));
            keep.extend(r.modifiers.iter().map(String::as_str));
        }
        for rel in &self.relations {
            keep.insert(&rel.from);
            keep.insert(&rel.to);
        }
        for e in &self.entities {
            keep.extend(e.components.iter().map(String::as_str));
        }
        let keep: HashSet<String> = keep.into_iter().map(String::from).collect();
        let (kept, removed): (Vec<_>, Vec<_>) = std::mem::take(&mut self.entities)
            .into_iter()
            .partition(|e| keep.contains(&e.id) || e.kind == EntityKind::Map);
        self.entities = kept;
        removed.into_iter().map(|e| e.id).collect()
    }

    /// Extract the sub-pathway consisting of the given reactions and everything they reference.
    pub fn subpathway(&self, reaction_ids: &[&str]) -> Result<Pathway> {
        let mut out = Pathway {
            id: format!("{}_sub", self.id),
            name: format!("{} (sub)", self.name),
            title: self.title.clone(),
            organism: self.organism.clone(),
            source: self.source,
            meta: self.meta.clone(),
            parameters: self.parameters.clone(),
            extra: self.extra.clone(),
            ..Default::default()
        };
        let mut ents: HashSet<String> = HashSet::new();
        for id in reaction_ids {
            let r = self.reaction(id).ok_or_else(|| Error::UnknownReaction((*id).into()))?;
            ents.extend(r.reactants.iter().chain(&r.products).map(|s| s.entity.clone()));
            ents.extend(r.modifiers.iter().cloned());
            out.reactions.push(r.clone());
        }
        // pull in complex members
        loop {
            let more: Vec<String> = self
                .entities
                .iter()
                .filter(|e| ents.contains(&e.id))
                .flat_map(|e| e.components.iter().cloned())
                .filter(|c| !ents.contains(c))
                .collect();
            if more.is_empty() {
                break;
            }
            ents.extend(more);
        }
        out.entities = self.entities.iter().filter(|e| ents.contains(&e.id)).cloned().collect();
        out.relations = self
            .relations
            .iter()
            .filter(|r| ents.contains(&r.from) && ents.contains(&r.to))
            .cloned()
            .collect();
        for c in &self.compartments {
            if out.entities.iter().any(|e| e.compartment.as_deref() == Some(&c.id)) {
                out.compartments.push(c.clone());
            }
        }
        Ok(out)
    }

    /// Merge another pathway into this one. Entities with the same id are unified (xrefs are
    /// merged, missing fields are filled in); reactions with an existing id are skipped.
    /// Returns `(entities_added, reactions_added)`.
    ///
    /// The operation is atomic: on error `self` is left unchanged.
    pub fn merge(&mut self, other: &Pathway) -> Result<(usize, usize)> {
        let mut work = self.clone();
        let counts = work.merge_unchecked(other)?;
        *self = work;
        Ok(counts)
    }

    fn merge_unchecked(&mut self, other: &Pathway) -> Result<(usize, usize)> {
        let mut added_e = 0;
        let mut added_r = 0;
        for c in &other.compartments {
            if self.compartment(&c.id).is_none() {
                self.compartments.push(c.clone());
            }
        }
        for e in &other.entities {
            match self.entity_mut(&e.id) {
                Some(mine) => {
                    for x in &e.xrefs {
                        if !mine.xrefs.contains(x) {
                            mine.xrefs.push(x.clone());
                        }
                    }
                    mine.compartment = mine.compartment.take().or_else(|| e.compartment.clone());
                    mine.formula = mine.formula.take().or_else(|| e.formula.clone());
                    mine.mass = mine.mass.or(e.mass);
                    mine.sequence = mine.sequence.take().or_else(|| e.sequence.clone());
                    mine.graphics = mine.graphics.take().or_else(|| e.graphics.clone());
                }
                None => {
                    if self.id_in_use(&e.id) {
                        return Err(Error::DuplicateId(e.id.clone()));
                    }
                    self.entities.push(e.clone());
                    added_e += 1;
                }
            }
        }
        for r in &other.reactions {
            if self.reaction(&r.id).is_none() {
                if self.id_in_use(&r.id) {
                    return Err(Error::DuplicateId(r.id.clone()));
                }
                self.reactions.push(r.clone());
                added_r += 1;
            }
        }
        for rel in &other.relations {
            if !self.relations.contains(rel) {
                self.relations.push(rel.clone());
            }
        }
        for (k, v) in &other.parameters {
            self.parameters.entry(k.clone()).or_insert(*v);
        }
        self.validate()?;
        Ok((added_e, added_r))
    }

    /// Prefix every id (entities, reactions, compartments) — useful before `merge`
    /// to avoid clashes between independent models.
    pub fn prefix_ids(&mut self, prefix: &str) {
        let p = |s: &str| format!("{prefix}{s}");
        let old_entities: Vec<String> = self.entities.iter().map(|e| e.id.clone()).collect();
        for id in &old_entities {
            // rename cannot fail: prefixed ids are checked below
            let new = p(id);
            if !self.id_in_use(&new) {
                let _ = self.rename_entity(id, &new);
            }
        }
        for r in &mut self.reactions {
            r.id = p(&r.id);
        }
        let comps: Vec<(String, String)> =
            self.compartments.iter().map(|c| (c.id.clone(), p(&c.id))).collect();
        for (old, new) in comps {
            for c in &mut self.compartments {
                if c.id == old {
                    c.id = new.clone();
                }
            }
            for e in &mut self.entities {
                if e.compartment.as_deref() == Some(old.as_str()) {
                    e.compartment = Some(new.clone());
                }
            }
        }
    }
}

// ── gene rule helpers ─────────────────────────────────────────

fn rename_in_rule(rule: &str, old: &str, new: &str) -> String {
    // token-wise replacement, preserving parentheses
    let mut out = String::new();
    let mut tok = String::new();
    let flush = |tok: &mut String, out: &mut String| {
        if !tok.is_empty() {
            out.push_str(if tok == old { new } else { tok.as_str() });
            tok.clear();
        }
    };
    for ch in rule.chars() {
        if ch.is_whitespace() || ch == '(' || ch == ')' {
            flush(&mut tok, &mut out);
            out.push(ch);
        } else {
            tok.push(ch);
        }
    }
    flush(&mut tok, &mut out);
    out
}

/// Evaluate a boolean gene rule (`and`/`or`, parentheses) with the given gene state.
/// Returns `None` if the rule is malformed.
pub fn eval_rule(rule: &str, present: &dyn Fn(&str) -> bool) -> Option<bool> {
    fn toks(s: &str) -> Vec<String> {
        s.replace('(', " ( ").replace(')', " ) ").split_whitespace().map(String::from).collect()
    }
    fn or(t: &[String], i: &mut usize, f: &dyn Fn(&str) -> bool) -> Option<bool> {
        let mut v = and(t, i, f)?;
        while t.get(*i).is_some_and(|x| x.eq_ignore_ascii_case("or")) {
            *i += 1;
            v |= and(t, i, f)?;
        }
        Some(v)
    }
    fn and(t: &[String], i: &mut usize, f: &dyn Fn(&str) -> bool) -> Option<bool> {
        let mut v = atom(t, i, f)?;
        while t.get(*i).is_some_and(|x| x.eq_ignore_ascii_case("and")) {
            *i += 1;
            v &= atom(t, i, f)?;
        }
        Some(v)
    }
    fn atom(t: &[String], i: &mut usize, f: &dyn Fn(&str) -> bool) -> Option<bool> {
        let tok = t.get(*i)?;
        *i += 1;
        if tok == "(" {
            let v = or(t, i, f)?;
            if t.get(*i)? != ")" {
                return None;
            }
            *i += 1;
            Some(v)
        } else if tok == ")" || tok.eq_ignore_ascii_case("and") || tok.eq_ignore_ascii_case("or") {
            None
        } else {
            Some(f(tok))
        }
    }
    let t = toks(rule);
    let mut i = 0;
    let v = or(&t, &mut i, present)?;
    (i == t.len()).then_some(v)
}
