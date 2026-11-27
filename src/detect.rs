//! Format detection from the document header.
//!
//! Instead of looking only at the name of the root element, the XML prolog is inspected:
//!
//! | Format  | Primary evidence                                              | Fallback (no header)                              |
//! |---------|---------------------------------------------------------------|---------------------------------------------------|
//! | KGML    | `<!DOCTYPE pathway SYSTEM "…genome.jp/kegg/xml/KGML_v0.7.1_.dtd">` | root `pathway` without namespace, `name` plus `org`/`number` or an `entry`/`relation`/`reaction` |
//! | GPML    | root `Pathway` with `xmlns="http://genmapp.org/GPML/…"` or `http://pathvisio.org/GPML/…` | – |
//! | SBML    | root `sbml` with `xmlns="http://www.sbml.org/sbml/level…"`    | root `sbml` without namespace                     |
//! | BioPAX  | root `RDF` with a `xmlns:*="http://www.biopax.org/release/biopax-level…"` | – |
//! | GraphML | root `graphml`                                                | –                                                 |
//!
//! A bare root element named `pathway` or `Pathway` is therefore no longer sufficient.

use crate::model::Format;

/// Result of the header analysis ([`crate::detect_format_info`]).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct FormatInfo {
    pub format: Format,
    /// Format version found in the header (`0.7.1` for KGML, `2013a` for GPML, `L3V1` for SBML,
    /// `level3` for BioPAX), if any.
    pub version: Option<String>,
    /// What the decision was based on (`"DOCTYPE"`, `"namespace"`, `"root attributes"`, `"root element"`, …).
    pub evidence: &'static str,
    /// The input was gzip-compressed (only set by the `*_bytes` functions).
    pub compressed: bool,
    /// Hints about versions the readers do not (fully) support, e.g. SBML Level 1, BioPAX Level 2.
    pub warnings: Vec<String>,
}

/// Everything the scanner learns about the prolog and the root start tag.
#[derive(Debug, Default)]
pub(crate) struct Head {
    pub doctype: Option<String>,
    pub root: String,
    pub attrs: Vec<(String, String)>,
    /// Up to [`BODY_PROBE`] bytes after the root start tag (for the structural fallbacks).
    pub body: String,
}

/// How much of the document after the root tag is searched by the structural fallbacks.
const BODY_PROBE: usize = 64 * 1024;

fn local(name: &str) -> &str {
    name.rsplit_once(':').map_or(name, |(_, l)| l)
}

/// Scan XML declaration, comments, processing instructions, DOCTYPE and the first start tag.
/// Returns `None` if the text does not start like an XML document.
pub(crate) fn scan_head(text: &str) -> Option<Head> {
    let mut s = text.trim_start_matches('\u{feff}').trim_start();
    let mut head = Head::default();
    loop {
        if !s.starts_with('<') {
            return None;
        }
        if let Some(r) = s.strip_prefix("<?") {
            s = r[r.find("?>")? + 2..].trim_start();
        } else if let Some(r) = s.strip_prefix("<!--") {
            s = r[r.find("-->")? + 3..].trim_start();
        } else if s.starts_with("<!DOCTYPE") || s.starts_with("<!doctype") {
            let b = s.as_bytes();
            let (mut i, mut depth, mut quote) = (0usize, 0i32, 0u8);
            while i < b.len() {
                let c = b[i];
                if quote != 0 {
                    if c == quote {
                        quote = 0;
                    }
                } else if c == b'"' || c == b'\'' {
                    quote = c;
                } else if c == b'[' {
                    depth += 1;
                } else if c == b']' {
                    depth -= 1;
                } else if c == b'>' && depth <= 0 {
                    break;
                }
                i += 1;
            }
            if i >= b.len() {
                return None;
            }
            head.doctype = Some(s[9..i].trim().to_string());
            s = s[i + 1..].trim_start();
        } else {
            break;
        }
    }
    // root start tag
    let s = &s[1..];
    let name_end = s.find(|c: char| c.is_whitespace() || c == '>' || c == '/')?;
    head.root = s[..name_end].to_string();
    if head.root.is_empty() {
        return None;
    }
    let mut rest = &s[name_end..];
    loop {
        rest = rest.trim_start();
        if rest.is_empty() {
            return None;
        }
        if rest.starts_with('>') || rest.starts_with("/>") {
            let mut end = rest.len().min(BODY_PROBE);
            while !rest.is_char_boundary(end) {
                end -= 1;
            }
            head.body = rest[..end].to_string();
            break;
        }
        let eq = rest.find('=')?;
        let key = rest[..eq].trim().to_string();
        let after = rest[eq + 1..].trim_start();
        let q = after.chars().next().filter(|c| *c == '"' || *c == '\'')?;
        let close = after[1..].find(q)?;
        head.attrs.push((key, after[1..1 + close].to_string()));
        rest = &after[close + 2..];
    }
    Some(head)
}

impl Head {
    fn attr(&self, k: &str) -> Option<&str> {
        self.attrs.iter().find(|(a, _)| a == k).map(|(_, v)| v.as_str())
    }
    /// Values of the default namespace and all prefixed namespace declarations.
    fn namespaces(&self) -> impl Iterator<Item = &str> {
        self.attrs.iter().filter(|(k, _)| k == "xmlns" || k.starts_with("xmlns:")).map(|(_, v)| v.as_str())
    }
    fn has_default_ns(&self) -> bool {
        self.attr("xmlns").is_some()
    }
}

fn lower(s: &str) -> String {
    s.to_ascii_lowercase()
}

/// Last path segment of a namespace URI (`…/GPML/2013a` → `2013a`).
fn last_segment(ns: &str) -> Option<String> {
    ns.trim_end_matches(['/', '#']).rsplit('/').next().filter(|s| !s.is_empty()).map(str::to_string)
}

pub(crate) fn classify(head: &Head) -> FormatInfo {
    let info = |format, version, evidence| FormatInfo { format, version, evidence, ..Default::default() };
    match local(&head.root) {
        "pathway" => {
            if let Some(dt) = &head.doctype {
                let l = lower(dt);
                if l.contains("kegg/xml/kgml") || l.contains("kgml_v") || l.contains("genome.jp/kegg/xml") {
                    // version from "KGML_v0.7.1_.dtd"
                    let version = l.find("kgml_v").map(|i| {
                        l[i + 6..].chars().take_while(|c| c.is_ascii_digit() || *c == '.').collect::<String>()
                    });
                    let version = version.map(|v| v.trim_end_matches('.').to_string()).filter(|v| !v.is_empty());
                    return info(Format::Kgml, version, "DOCTYPE");
                }
            }
            // No (usable) DOCTYPE: structural check of the root attributes; KGML has no namespace.
            let has_kgml_child = ["<entry", "<relation", "<reaction"].iter().any(|t| head.body.contains(t));
            if !head.has_default_ns()
                && head.attr("name").is_some()
                && (head.attr("org").is_some() || head.attr("number").is_some() || has_kgml_child)
            {
                return info(Format::Kgml, None, "root attributes");
            }
            info(Format::Unknown, None, "root <pathway> without KGML header")
        }
        "Pathway" => {
            for ns in head.namespaces() {
                let l = lower(ns);
                if l.contains("genmapp.org/gpml") || l.contains("pathvisio.org/gpml") {
                    let mut i = info(Format::Gpml, last_segment(ns), "namespace");
                    if let Some(v) = i.version.as_deref() {
                        let year: u32 = v.chars().take(4).collect::<String>().parse().unwrap_or(0);
                        if year > 2013 {
                            i.warnings.push(format!("GPML {v} is newer than 2013a; elements added later are ignored"));
                        }
                    }
                    return i;
                }
            }
            // No namespace at all: accept only if it is structured like GPML (Name attribute and
            // typical GPML child elements).
            if !head.has_default_ns()
                && head.attr("Name").is_some()
                && ["<Graphics", "<DataNode", "<Interaction", "<Label", "<Shape", "<Group", "<InfoBox"].iter().any(|t| head.body.contains(t))
            {
                let mut i = info(Format::Gpml, None, "root structure");
                i.warnings.push("GPML without namespace: version unknown, 2013a coordinates assumed".into());
                return i;
            }
            info(Format::Unknown, None, "root <Pathway> without GPML namespace")
        }
        "sbml" => {
            for ns in head.namespaces() {
                if lower(ns).contains("sbml.org/sbml/level") {
                    let lv = head.attr("level").map(|l| format!("L{l}"));
                    let v = head.attr("version").map(|v| format!("V{v}"));
                    let version = match (lv, v) {
                        (Some(a), Some(b)) => Some(format!("{a}{b}")),
                        _ => last_segment(ns),
                    };
                    let mut i = info(Format::Sbml, version, "namespace");
                    if head.attr("level") == Some("1") || lower(ns).contains("/level1") {
                        i.warnings.push("SBML Level 1 is not supported (Level 2 and 3 only)".into());
                    }
                    return i;
                }
            }
            // No SBML namespace: only acceptable if the document declares no namespaces at all.
            if head.namespaces().next().is_none() {
                return info(Format::Sbml, None, "root element");
            }
            info(Format::Unknown, None, "root <sbml> with a foreign namespace")
        }
        "RDF" => {
            for ns in head.namespaces() {
                let l = lower(ns);
                if l.contains("biopax.org/release/biopax-level") {
                    let version = l.find("biopax-level").map(|i| {
                        format!("level{}", l[i + 12..].chars().take_while(|c| c.is_ascii_digit()).collect::<String>())
                    });
                    let mut i = info(Format::BioPax, version, "namespace");
                    if i.version.as_deref() != Some("level3") {
                        i.warnings.push(format!("BioPAX {} is not supported (Level 3 only)", i.version.as_deref().unwrap_or("?")));
                    }
                    return i;
                }
            }
            info(Format::Unknown, None, "RDF document without BioPAX namespace")
        }
        "graphml" => info(Format::GraphMl, None, "root element"),
        _ => info(Format::Unknown, None, "unknown root element"),
    }
}
