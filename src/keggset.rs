//! KEGG map sets (merging only – showing / hiding layers is up to the application): all KGML files with the same map number in a folder (e.g. `hsa00010.xml`,
//! `ko00010.xml`, `ec00010.xml`, `rn00010.xml`) are merged into one pathway that is drawn like the
//! KEGG map image.
//!
//! KEGG ships the same map layout for every organism / reference layer: the entry ids and the
//! coordinates are identical, only the content of the boxes differs (gene symbols, KO numbers,
//! EC numbers, reaction numbers). The merged pathway therefore keeps
//! * compounds and sub-map links once (entry id as entity id),
//! * one entity per layer and box (`<layer>_<entry id>`, e.g. `ec_13`, `hsa_13`, `ko_13`),
//! * one reaction per box with all layer entities of that box as modifiers.

use crate::{Entity, EntityKind, Format, Pathway, Reaction, Relation};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LayerKind {
    Enzyme,
    Protein,
    Gene,
    Reaction,
}

impl LayerKind {
    pub fn entity_kind(self) -> EntityKind {
        match self {
            LayerKind::Enzyme => EntityKind::Enzyme,
            LayerKind::Protein => EntityKind::Protein,
            LayerKind::Gene => EntityKind::Gene,
            LayerKind::Reaction => EntityKind::Other,
        }
    }
    fn order(self) -> u8 {
        match self {
            LayerKind::Enzyme => 0,
            LayerKind::Protein => 1,
            LayerKind::Gene => 2,
            LayerKind::Reaction => 3,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Layer {
    /// KGML `org` attribute: `ec`, `ko`, `rn` or an organism code such as `hsa`.
    pub key: String,
    pub kind: LayerKind,
    pub title: String,
    pub file: PathBuf,
}

#[derive(Debug, Clone, Copy)]
pub struct BoxGeom {
    pub x: f32,
    pub y: f32,
}

#[derive(Debug, Clone, Default)]
pub struct MapSet {
    pub number: String,
    pub title: String,
    pub layers: Vec<Layer>,
    /// Box geometry by KGML entry id (identical in all files).
    pub boxes: HashMap<String, BoxGeom>,
}

pub fn layer_kind(org: &str) -> LayerKind {
    match org {
        "ec" => LayerKind::Enzyme,
        "ko" => LayerKind::Protein,
        "rn" => LayerKind::Reaction,
        _ => LayerKind::Gene,
    }
}

fn layer_title(org: &str) -> String {
    match layer_kind(org) {
        LayerKind::Enzyme => "Enzymes (EC)".into(),
        LayerKind::Protein => "Orthologs (KO)".into(),
        LayerKind::Reaction => "Reactions (RN)".into(),
        LayerKind::Gene => format!("Genes ({org})"),
    }
}

/// `…hsa00010` → `("hsa", "00010")`; the map number is the trailing run of (at least five) digits.
pub fn split_stem(stem: &str) -> Option<(String, String)> {
    let digits = stem.chars().rev().take_while(|c| c.is_ascii_digit()).count();
    if digits < 5 {
        return None;
    }
    let (head, num) = stem.split_at(stem.len() - digits);
    let org: String = head.chars().rev().take_while(|c| c.is_ascii_alphabetic()).collect::<Vec<_>>().into_iter().rev().collect();
    Some((org, num.to_string()))
}

fn is_kgml_name(p: &Path) -> bool {
    p.extension().and_then(|e| e.to_str()).is_some_and(|e| matches!(e.to_ascii_lowercase().as_str(), "xml" | "kgml"))
}

/// All KGML files of a folder grouped by map number. A file path stands for its folder, with that
/// file's map number listed first.
pub fn discover(path: &Path) -> Vec<(String, Vec<PathBuf>)> {
    let (dir, prefer) = if path.is_dir() {
        (path.to_path_buf(), None)
    } else {
        let num = path.file_stem().and_then(|s| s.to_str()).and_then(split_stem).map(|(_, n)| n);
        (path.parent().map(Path::to_path_buf).unwrap_or_default(), num)
    };
    let mut groups: BTreeMap<String, Vec<PathBuf>> = BTreeMap::new();
    if let Ok(rd) = std::fs::read_dir(&dir) {
        for e in rd.filter_map(|e| e.ok()) {
            let p = e.path();
            if !p.is_file() || !is_kgml_name(&p) {
                continue;
            }
            if let Some((_, n)) = p.file_stem().and_then(|s| s.to_str()).and_then(split_stem) {
                groups.entry(n).or_default().push(p);
            }
        }
    }
    let mut out: Vec<(String, Vec<PathBuf>)> = groups.into_iter().collect();
    for (_, v) in &mut out {
        v.sort();
    }
    if let Some(n) = prefer {
        out.sort_by_key(|(id, _)| *id != n);
    }
    out
}

fn first_label(l: &str) -> String {
    let s = l.split(',').next().unwrap_or(l).trim();
    s.replace("...", "…")
}

fn short_rn(name: &str) -> String {
    name.split_whitespace().next().unwrap_or(name).trim_start_matches("rn:").to_string()
}

fn geom_of(e: &Entity) -> Option<BoxGeom> {
    e.graphics.as_ref().map(|g| BoxGeom { x: g.x as f32, y: g.y as f32 })
}

/// Merge the given KGML files (same map number, different layers) into one pathway.
pub fn merge(files: &[PathBuf]) -> std::result::Result<(Pathway, MapSet), String> {
    if files.is_empty() {
        return Err("no KGML files".into());
    }
    let mut parsed: Vec<(String, PathBuf, Pathway)> = Vec::new();
    for f in files {
        let p = crate::kgml::read_file(f).map_err(|e| format!("{}: {e}", f.display()))?;
        let org = p.organism.clone().filter(|o| !o.is_empty()).or_else(|| f.file_stem().and_then(|s| s.to_str()).and_then(split_stem).map(|(o, _)| o)).unwrap_or_else(|| "map".into());
        parsed.push((org, f.clone(), p));
    }
    parsed.sort_by(|a, b| layer_kind(&a.0).order().cmp(&layer_kind(&b.0).order()).then_with(|| a.0.cmp(&b.0)));
    let have_ko = parsed.iter().any(|(o, ..)| o == "ko");

    let number = parsed[0].2.extra.get("kgml_number").cloned().unwrap_or_else(|| parsed[0].2.id.clone());
    let title = parsed.iter().find_map(|(_, _, p)| p.title.clone()).unwrap_or_else(|| format!("Map {number}"));
    let mut out = Pathway::default();
    out.id = number.clone();
    out.name = title.clone();
    out.title = Some(title.clone());
    out.organism = parsed.iter().map(|(o, ..)| o.as_str()).find(|o| !matches!(*o, "ec" | "ko" | "rn" | "map")).map(str::to_string);
    out.source = Format::Kgml;
    out.meta.link = parsed[0].2.meta.link.clone();
    out.meta.created = parsed[0].2.meta.created.clone();

    let mut map = MapSet { number, title, ..Default::default() };
    let mut reaction_of_box: HashMap<String, usize> = HashMap::new();
    let mut used_rids: HashSet<String> = HashSet::new();
    let mut seen_rel: HashSet<(String, String, String, String)> = HashSet::new();

    for (org, path, p) in &parsed {
        let kind = layer_kind(org);
        map.layers.push(Layer { key: org.clone(), kind, title: layer_title(org), file: path.clone() });
        let mut mine: HashSet<String> = HashSet::new();

        for e in &p.entities {
            let ktype = e.extra.get("kgml_type").map(String::as_str).unwrap_or("");
            if let Some(g) = geom_of(e) {
                map.boxes.entry(e.id.clone()).or_insert(g);
            }
            if ktype == "reaction" {
                continue; // the reaction layer is drawn from the reaction itself
            }
            let shared = matches!(e.kind, EntityKind::Compound | EntityKind::Map | EntityKind::Group) || (e.kind == EntityKind::Other && ktype != "ortholog");
            if shared {
                if out.entity(&e.id).is_none() {
                    let mut c = e.clone();
                    if let Some(g) = &c.graphics {
                        if c.kind == EntityKind::Map {
                            if let Some(l) = &g.label {
                                c.display_name = Some(l.trim_start_matches("TITLE:").to_string());
                            }
                        }
                    }
                    out.entities.push(c);
                }
                continue;
            }
            if ktype == "ortholog" && org != "ko" && have_ko {
                continue;
            }
            let mut c = e.clone();
            c.id = format!("{org}_{}", e.id);
            c.kind = if ktype == "ortholog" { EntityKind::Protein } else { kind.entity_kind() };
            c.display_name = e.graphics.as_ref().and_then(|g| g.label.as_deref()).map(first_label).filter(|s| !s.is_empty());
            c.extra.insert("kegg_layer".into(), org.clone());
            c.extra.insert("kegg_box".into(), e.id.clone());
            mine.insert(e.id.clone());
            out.entities.push(c);
        }

        for rel in &p.relations {
            let map_id = |id: &String| if mine.contains(id) { format!("{org}_{id}") } else { id.clone() };
            let (from, to) = (map_id(&rel.from), map_id(&rel.to));
            let sub = rel.subtypes.iter().map(|(a, b)| format!("{a}={b}")).collect::<Vec<_>>().join(",");
            if seen_rel.insert((from.clone(), to.clone(), rel.kind.clone(), sub)) {
                out.relations.push(Relation { from, to, kind: rel.kind.clone(), subtypes: rel.subtypes.clone() });
            }
        }

        for r in &p.reactions {
            let Some(entry) = r.extra.get("kgml_entry").cloned() else { continue };
            let modifier = mine.contains(&entry).then(|| format!("{org}_{entry}"));
            if let Some(&i) = reaction_of_box.get(&entry) {
                if let Some(m) = modifier {
                    if !out.reactions[i].modifiers.contains(&m) {
                        out.reactions[i].modifiers.push(m);
                    }
                }
                continue;
            }
            let base = r.name.split_whitespace().collect::<Vec<_>>().join("+");
            let base = if base.is_empty() { format!("R{entry}") } else { base };
            let mut id = base.clone();
            let mut n = 2;
            while used_rids.contains(&id) {
                id = format!("{base}#{n}");
                n += 1;
            }
            used_rids.insert(id.clone());
            let mut nr = Reaction::new(&id, r.reversible);
            nr.name = r.name.clone();
            nr.xrefs = r.xrefs.clone();
            nr.reactants = r.reactants.clone();
            nr.products = r.products.clone();
            nr.modifiers = modifier.into_iter().collect();
            nr.display_name = Some(short_rn(&r.name));
            nr.extra.insert("kegg_box".into(), entry.clone());
            reaction_of_box.insert(entry, out.reactions.len());
            out.reactions.push(nr);
        }
    }
    // relations of the reaction layer point to reaction boxes, which are not entities
    let ids: HashSet<String> = out.entities.iter().map(|e| e.id.clone()).collect();
    out.relations.retain(|r| ids.contains(&r.from) && ids.contains(&r.to));
    Ok((out, map))
}


#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stems_are_split() {
        assert_eq!(split_stem("hsa00010"), Some(("hsa".into(), "00010".into())));
        assert_eq!(split_stem("ko00010"), Some(("ko".into(), "00010".into())));
        assert_eq!(split_stem("x12"), None);
    }
}
