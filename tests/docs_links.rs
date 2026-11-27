//! Relative links in the Markdown files must point to existing files and headings; the English and
//! German documentation must have the same structure.
use std::path::{Path, PathBuf};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn md_files() -> Vec<PathBuf> {
    let mut v = vec![];
    for f in ["README.md", "README.de.md", "CHANGELOG.md"] {
        v.push(Path::new(ROOT).join(f));
    }
    for e in std::fs::read_dir(Path::new(ROOT).join("docs")).unwrap() {
        let p = e.unwrap().path();
        if p.extension().is_some_and(|x| x == "md") {
            v.push(p);
        }
    }
    v
}

/// GitHub-style heading anchor.
fn slug(h: &str) -> String {
    h.trim()
        .to_lowercase()
        .chars()
        .filter(|c| c.is_alphanumeric() || *c == ' ' || *c == '-' || *c == '_')
        .map(|c| if c == ' ' { '-' } else { c })
        .collect()
}

fn headings(text: &str) -> Vec<String> {
    let mut in_code = false;
    let mut v = vec![];
    for l in text.lines() {
        if l.trim_start().starts_with("```") {
            in_code = !in_code;
        } else if !in_code && l.starts_with('#') {
            v.push(slug(l.trim_start_matches('#')));
        }
    }
    v
}

fn links(text: &str) -> Vec<String> {
    let mut v = vec![];
    let mut in_code = false;
    for l in text.lines() {
        if l.trim_start().starts_with("```") {
            in_code = !in_code;
            continue;
        }
        if in_code {
            continue;
        }
        let mut rest = l;
        while let Some(i) = rest.find("](") {
            rest = &rest[i + 2..];
            if let Some(j) = rest.find(')') {
                v.push(rest[..j].to_string());
            }
        }
    }
    v
}

#[test]
fn relative_links_resolve() {
    let mut bad = vec![];
    for f in md_files() {
        let text = std::fs::read_to_string(&f).unwrap();
        for l in links(&text) {
            if l.contains("://") || l.starts_with("mailto:") {
                continue;
            }
            let (path, anchor) = l.split_once('#').map_or((l.as_str(), None), |(p, a)| (p, Some(a)));
            let target = if path.is_empty() { f.clone() } else { f.parent().unwrap().join(path) };
            if !target.exists() {
                bad.push(format!("{}: {l} (file missing)", f.display()));
                continue;
            }
            if let Some(a) = anchor.filter(|_| target.extension().is_some_and(|x| x == "md")) {
                let t = std::fs::read_to_string(&target).unwrap();
                if !headings(&t).iter().any(|h| h == a) {
                    bad.push(format!("{}: {l} (heading missing)", f.display()));
                }
            }
        }
    }
    assert!(bad.is_empty(), "broken links:\n{}", bad.join("\n"));
}

#[test]
fn english_and_german_docs_have_the_same_structure() {
    let en = std::fs::read_to_string(Path::new(ROOT).join("docs/DOCUMENTATION.md")).unwrap();
    let de = std::fs::read_to_string(Path::new(ROOT).join("docs/DOKUMENTATION.de.md")).unwrap();
    let count = |t: &str, p: &str| t.lines().filter(|l| l.starts_with(p)).count();
    assert_eq!(count(&en, "## "), count(&de, "## "), "number of ## sections");
    assert_eq!(count(&en, "### "), count(&de, "### "), "number of ### sections");
    // every function named in a table's first column exists in both files
    let names = |t: &str| -> std::collections::BTreeSet<String> {
        t.lines()
            .filter(|l| l.starts_with("| `"))
            .filter_map(|l| l.split('`').nth(1))
            .map(|s| s.split('(').next().unwrap().to_string())
            .collect()
    };
    let (a, b) = (names(&en), names(&de));
    let only_en: Vec<_> = a.difference(&b).collect();
    let only_de: Vec<_> = b.difference(&a).collect();
    assert!(only_en.is_empty() && only_de.is_empty(), "only in EN: {only_en:?}; only in DE: {only_de:?}");
}
