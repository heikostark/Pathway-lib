//! Graphical properties of single elements (colours, shape, size, label placement).
//!
//! They are stored as plain strings in the `extra` map of an entity or reaction, so they survive
//! undo / redo and every format that keeps `extra` (JSON, …):
//!
//! | key | meaning |
//! |---|---|
//! | `g_fill`, `g_line`, `g_text` | fill, outline and label colour (`#rrggbb`) |
//! | `g_shape` | `circle`, `box` or `rounded` |
//! | `g_w`, `g_h` | width and height (diameter for circles) |
//! | `g_font`, `g_lw` | label size and outline width |
//! | `g_hide` | `1` = do not draw the element |
//! | `route` | line routing override of a reaction, see [`crate::routing::Mode::key`] |
//! | `label_at`, `label_dx`, `label_dy` | label placement and offset |

use crate::geom::Point;
use crate::palette::Rgb;
use std::collections::BTreeMap;

/// All property keys that [`reset`] removes.
pub const PROPS: [&str; 9] = ["g_fill", "g_line", "g_text", "g_shape", "g_w", "g_h", "g_font", "g_lw", "g_hide"];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ShapeKind {
    Circle,
    Box,
    Rounded,
}

impl ShapeKind {
    pub const ALL: [ShapeKind; 3] = [ShapeKind::Circle, ShapeKind::Box, ShapeKind::Rounded];
    pub fn name(self) -> &'static str {
        match self {
            ShapeKind::Circle => "Circle",
            ShapeKind::Box => "Box",
            ShapeKind::Rounded => "Rounded box",
        }
    }
    pub fn key(self) -> &'static str {
        match self {
            ShapeKind::Circle => "circle",
            ShapeKind::Box => "box",
            ShapeKind::Rounded => "rounded",
        }
    }
}

/// The graphical properties of one element; `None` = use the default.
#[derive(Clone, Default, Debug, PartialEq)]
pub struct Gfx {
    pub fill: Option<Rgb>,
    pub line: Option<Rgb>,
    pub text: Option<Rgb>,
    pub shape: Option<ShapeKind>,
    pub w: Option<f32>,
    pub h: Option<f32>,
    pub font: Option<f32>,
    pub lw: Option<f32>,
    pub hidden: bool,
}

/// `[r, g, b]` → `#rrggbb`.
pub fn hex(c: Rgb) -> String {
    format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}

/// `#rrggbb` → `[r, g, b]`.
pub fn parse_hex(s: &str) -> Option<Rgb> {
    let s = s.strip_prefix('#')?;
    if s.len() != 6 {
        return None;
    }
    let v = u32::from_str_radix(s, 16).ok()?;
    Some([(v >> 16) as u8, (v >> 8) as u8, v as u8])
}

impl Gfx {
    pub fn from_extra(x: &BTreeMap<String, String>) -> Gfx {
        let num = |k: &str| x.get(k).and_then(|v| v.parse::<f32>().ok()).filter(|v| *v > 0.0);
        Gfx {
            fill: x.get("g_fill").and_then(|v| parse_hex(v)),
            line: x.get("g_line").and_then(|v| parse_hex(v)),
            text: x.get("g_text").and_then(|v| parse_hex(v)),
            shape: x.get("g_shape").and_then(|v| ShapeKind::ALL.into_iter().find(|s| s.key() == v)),
            w: num("g_w"),
            h: num("g_h"),
            font: num("g_font"),
            lw: num("g_lw"),
            hidden: x.get("g_hide").is_some_and(|v| v == "1"),
        }
    }
}

/// Set (`Some`) or remove (`None`) one property in an `extra` map.
pub fn set_prop(extra: &mut BTreeMap<String, String>, prop: &str, val: Option<String>) {
    match val {
        Some(v) => {
            extra.insert(prop.to_string(), v);
        }
        None => {
            extra.remove(prop);
        }
    }
}

/// Remove all graphical properties and the routing override.
pub fn reset(extra: &mut BTreeMap<String, String>) {
    for q in PROPS {
        extra.remove(q);
    }
    extra.remove("route");
}

// ---------------------------------------------------------------------------------------------
// label placement

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LabelAt {
    Auto,
    Center,
    Right,
    Left,
    Above,
    Below,
}

impl LabelAt {
    pub const ALL: [LabelAt; 6] = [LabelAt::Auto, LabelAt::Center, LabelAt::Right, LabelAt::Left, LabelAt::Above, LabelAt::Below];
    pub fn name(self) -> &'static str {
        match self {
            LabelAt::Auto => "Automatic",
            LabelAt::Center => "Centred (inside)",
            LabelAt::Right => "Right",
            LabelAt::Left => "Left",
            LabelAt::Above => "Above",
            LabelAt::Below => "Below",
        }
    }
    pub fn key(self) -> &'static str {
        match self {
            LabelAt::Auto => "auto",
            LabelAt::Center => "center",
            LabelAt::Right => "right",
            LabelAt::Left => "left",
            LabelAt::Above => "above",
            LabelAt::Below => "below",
        }
    }
    pub fn parse(s: &str) -> LabelAt {
        LabelAt::ALL.into_iter().find(|a| a.key() == s).unwrap_or(LabelAt::Auto)
    }
}

/// Label placement and offset (world units) of an element.
pub fn label_cfg(extra: &BTreeMap<String, String>) -> (LabelAt, Point) {
    let at = extra.get("label_at").map(|s| LabelAt::parse(s)).unwrap_or(LabelAt::Auto);
    let f = |k: &str| extra.get(k).and_then(|v| v.parse::<f32>().ok()).unwrap_or(0.0);
    (at, Point::new(f("label_dx"), f("label_dy")))
}

/// Change placement and / or offset; `Auto` and a zero offset remove their keys.
pub fn set_label_cfg(extra: &mut BTreeMap<String, String>, at: Option<LabelAt>, off: Option<Point>) {
    if let Some(a) = at {
        if a == LabelAt::Auto {
            extra.remove("label_at");
        } else {
            extra.insert("label_at".into(), a.key().into());
        }
    }
    if let Some(o) = off {
        if o.length() < 0.05 {
            extra.remove("label_dx");
            extra.remove("label_dy");
        } else {
            extra.insert("label_dx".into(), format!("{:.2}", o.x));
            extra.insert("label_dy".into(), format!("{:.2}", o.y));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn properties_roundtrip() {
        let mut x = BTreeMap::new();
        set_prop(&mut x, "g_fill", Some(hex([255, 0, 16])));
        set_prop(&mut x, "g_shape", Some("rounded".into()));
        set_prop(&mut x, "g_hide", Some("1".into()));
        let g = Gfx::from_extra(&x);
        assert_eq!(g.fill, Some([255, 0, 16]));
        assert_eq!(g.shape, Some(ShapeKind::Rounded));
        assert!(g.hidden);
        reset(&mut x);
        assert_eq!(Gfx::from_extra(&x), Gfx::default());
        set_label_cfg(&mut x, Some(LabelAt::Left), Some(Point::new(3.0, -2.0)));
        assert_eq!(label_cfg(&x), (LabelAt::Left, Point::new(3.0, -2.0)));
        set_label_cfg(&mut x, Some(LabelAt::Auto), Some(Point::ZERO));
        assert!(x.is_empty());
    }
}
