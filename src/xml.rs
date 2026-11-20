//! A tiny owned XML tree built on top of `quick-xml`.
//!
//! All three formats are small enough (per element) to be handled comfortably as a tree.
//! Namespace prefixes are kept verbatim, lookups work on *local names* so that
//! `fbc:lowerFluxBound` / `lowerFluxBound` and `rdf:ID` / `ID` are treated alike.

use crate::error::{Error, Result};
use quick_xml::events::{BytesEnd, BytesStart, BytesText, Event};
use quick_xml::{Reader, Writer};
use std::io::Write;

#[derive(Debug, Clone, PartialEq)]
pub enum Node {
    Element(Element),
    Text(String),
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Element {
    /// Qualified name as written in the document (e.g. `fbc:geneProduct`).
    pub name: String,
    pub attrs: Vec<(String, String)>,
    pub children: Vec<Node>,
}

/// Maximum element nesting accepted by the parser (protects against stack exhaustion).
const MAX_DEPTH: usize = 256;

pub(crate) fn local(name: &str) -> &str {
    name.rsplit_once(':').map(|(_, l)| l).unwrap_or(name)
}

impl Element {
    pub fn new(name: impl Into<String>) -> Self {
        Element {
            name: name.into(),
            ..Default::default()
        }
    }

    pub fn local_name(&self) -> &str {
        local(&self.name)
    }

    /// Attribute lookup: exact qualified name first, then by local name.
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attrs
            .iter()
            .find(|(k, _)| k == key)
            .or_else(|| self.attrs.iter().find(|(k, _)| local(k) == local(key)))
            .map(|(_, v)| v.as_str())
    }

    pub fn set_attr(&mut self, key: impl Into<String>, value: impl Into<String>) {
        let (key, value) = (key.into(), value.into());
        if let Some(slot) = self.attrs.iter_mut().find(|(k, _)| *k == key) {
            slot.1 = value;
        } else {
            self.attrs.push((key, value));
        }
    }

    pub fn with_attr(mut self, key: impl Into<String>, value: impl Into<String>) -> Self {
        self.set_attr(key, value);
        self
    }

    pub fn with_text(mut self, text: impl Into<String>) -> Self {
        self.children.push(Node::Text(text.into()));
        self
    }

    pub fn push(&mut self, child: Element) {
        self.children.push(Node::Element(child));
    }

    pub fn with_child(mut self, child: Element) -> Self {
        self.push(child);
        self
    }

    pub fn elements(&self) -> impl Iterator<Item = &Element> {
        self.children.iter().filter_map(|n| match n {
            Node::Element(e) => Some(e),
            Node::Text(_) => None,
        })
    }

    /// First child element with the given local name.
    pub fn child(&self, local_name: &str) -> Option<&Element> {
        self.elements().find(|e| e.local_name() == local_name)
    }

    pub fn children_named<'a, 'b>(
        &'a self,
        local_name: &'b str,
    ) -> impl Iterator<Item = &'a Element> + use<'a, 'b> {
        self.elements().filter(move |e| e.local_name() == local_name)
    }

    /// Concatenated, trimmed direct text content.
    pub fn text(&self) -> String {
        let mut s = String::new();
        for n in &self.children {
            if let Node::Text(t) = n {
                s.push_str(t);
            }
        }
        s.trim().to_string()
    }

    /// All descendant elements (depth first, excluding `self`).
    pub fn descendants(&self) -> Vec<&Element> {
        fn walk<'a>(e: &'a Element, out: &mut Vec<&'a Element>) {
            for c in e.elements() {
                out.push(c);
                walk(c, out);
            }
        }
        let mut out = Vec::new();
        walk(self, &mut out);
        out
    }

    /// Parse a single-rooted XML fragment / document.
    pub fn parse(xml: &str) -> Result<Element> {
        let mut reader = Reader::from_str(xml);
        let mut stack: Vec<Element> = Vec::new();
        let mut root: Option<Element> = None;

        fn start_to_element(e: &BytesStart<'_>) -> Result<Element> {
            let mut el = Element::new(e.name().as_ref().to_string());
            for a in e.attributes() {
                let a = a?;
                let key = a.key.as_ref().to_string();
                let val = a.normalized_value(quick_xml::XmlVersion::Implicit1_0)?.into_owned();
                el.attrs.push((key, val));
            }
            Ok(el)
        }

        fn push_text(stack: &mut [Element], text: &str) {
            if let Some(top) = stack.last_mut() {
                if let Some(Node::Text(t)) = top.children.last_mut() {
                    t.push_str(text);
                } else {
                    top.children.push(Node::Text(text.to_string()));
                }
            }
        }

        fn finish(mut el: Element) -> Element {
            // Drop purely structural whitespace between child elements.
            if el.elements().next().is_some() {
                el.children
                    .retain(|n| !matches!(n, Node::Text(t) if t.trim().is_empty()));
            }
            el
        }

        loop {
            match reader.read_event()? {
                Event::Start(e) => {
                    if stack.len() >= MAX_DEPTH {
                        return Err(Error::Xml(format!("elements nested deeper than {MAX_DEPTH} levels")));
                    }
                    stack.push(start_to_element(&e)?)
                }
                Event::Empty(e) => {
                    let el = start_to_element(&e)?;
                    match stack.last_mut() {
                        Some(p) => p.push(el),
                        None => root = Some(el),
                    }
                }
                Event::End(_) => {
                    let el = finish(stack.pop().ok_or_else(|| Error::Xml("unbalanced end tag".into()))?);
                    match stack.last_mut() {
                        Some(p) => p.push(el),
                        None => root = Some(el),
                    }
                }
                Event::Text(t) => push_text(&mut stack, &t.xml10_content()),
                Event::CData(c) => push_text(&mut stack, &c.into_inner()),
                Event::GeneralRef(r) => {
                    let raw = format!("&{};", r.xml10_content());
                    let resolved = quick_xml::escape::unescape(&raw)?;
                    push_text(&mut stack, &resolved);
                }
                Event::Eof => break,
                _ => {}
            }
        }
        if !stack.is_empty() {
            return Err(Error::Xml("unexpected end of document".into()));
        }
        root.ok_or_else(|| Error::Xml("document has no root element".into()))
    }

    fn write_to<W: Write>(&self, w: &mut Writer<W>) -> Result<()> {
        let mut start = BytesStart::new(self.name.as_str());
        for (k, v) in &self.attrs {
            start.push_attribute((k.as_str(), v.as_str()));
        }
        if self.children.is_empty() {
            w.write_event(Event::Empty(start))?;
        } else if self.elements().next().is_none() {
            w.write_event(Event::Start(start))?;
            let text: String = self
                .children
                .iter()
                .filter_map(|n| match n {
                    Node::Text(t) => Some(t.as_str()),
                    _ => None,
                })
                .collect();
            w.write_event(Event::Text(BytesText::new(&text)))?;
            w.write_event(Event::End(BytesEnd::new(self.name.as_str())))?;
        } else {
            w.write_event(Event::Start(start))?;
            for c in self.elements() {
                c.write_to(w)?;
            }
            w.write_event(Event::End(BytesEnd::new(self.name.as_str())))?;
        }
        Ok(())
    }

    /// Serialise without XML declaration (indented, 2 spaces).
    pub fn to_xml_string(&self) -> Result<String> {
        let mut w = Writer::new_with_indent(Vec::new(), b' ', 2);
        self.write_to(&mut w)?;
        String::from_utf8(w.into_inner()).map_err(|e| Error::Xml(e.to_string()))
    }

    /// Serialise as a complete document including the XML declaration.
    pub fn to_document(&self) -> Result<String> {
        Ok(format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n{}\n",
            self.to_xml_string()?
        ))
    }
}
