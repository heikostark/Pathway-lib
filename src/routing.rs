//! Automatic routing of reaction lines (straight, right-angle, stepped, curved, obstacle-avoiding).
//! A single reaction can override the map-wide mode with `extra["route"]` (see [`Mode::key`]).

use crate::geom::{Point, Rect};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Mode {
    /// KEGG style: straight, or the right-angle elbow that passes closest to the enzyme box.
    Auto,
    Straight,
    /// Horizontal first, then vertical.
    ElbowHV,
    /// Vertical first, then horizontal.
    ElbowVH,
    /// Horizontal – vertical – horizontal, bending halfway (or at the reaction box).
    ZHorizontal,
    /// Vertical – horizontal – vertical.
    ZVertical,
    /// Tries all of the above and takes the route that crosses the fewest elements.
    Smart,
    Curved,
}

impl Mode {
    pub const ALL: [Mode; 8] = [Mode::Auto, Mode::Straight, Mode::ElbowHV, Mode::ElbowVH, Mode::ZHorizontal, Mode::ZVertical, Mode::Smart, Mode::Curved];
    pub fn name(self) -> &'static str {
        match self {
            Mode::Auto => "Automatic (KEGG style)",
            Mode::Straight => "Straight lines",
            Mode::ElbowHV => "Right angle: horizontal first",
            Mode::ElbowVH => "Right angle: vertical first",
            Mode::ZHorizontal => "Stepped: horizontal – vertical – horizontal",
            Mode::ZVertical => "Stepped: vertical – horizontal – vertical",
            Mode::Smart => "Smart: avoid crossing elements",
            Mode::Curved => "Curved lines",
        }
    }
    pub fn key(self) -> &'static str {
        match self {
            Mode::Auto => "auto",
            Mode::Straight => "straight",
            Mode::ElbowHV => "hv",
            Mode::ElbowVH => "vh",
            Mode::ZHorizontal => "zh",
            Mode::ZVertical => "zv",
            Mode::Smart => "smart",
            Mode::Curved => "curved",
        }
    }
    pub fn parse(s: &str) -> Option<Mode> {
        Mode::ALL.into_iter().find(|m| m.key() == s)
    }
}

/// How reactions with several substrates / products are drawn.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Hub {
    /// Direct lines for KEGG reaction boxes (the box sits on the line), otherwise through the reaction marker.
    Auto,
    /// Every reaction runs through its reaction marker.
    Always,
    /// Never use a junction: connect each substrate to its nearest product.
    Never,
}

impl Hub {
    pub const ALL: [Hub; 3] = [Hub::Auto, Hub::Always, Hub::Never];
    pub fn name(self) -> &'static str {
        match self {
            Hub::Auto => "Through the reaction marker (KEGG boxes: direct)",
            Hub::Always => "Always through the reaction marker",
            Hub::Never => "Never: connect substrates to products directly",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct RouteOpts {
    pub mode: Mode,
    pub hub: Hub,
}

impl Default for RouteOpts {
    fn default() -> Self {
        RouteOpts { mode: Mode::Auto, hub: Hub::Auto }
    }
}

fn dist_seg(p: Point, a: Point, b: Point) -> f32 {
    let ab = b - a;
    let l2 = ab.length_sq();
    if l2 < 1e-6 {
        return (p - a).length();
    }
    let t = (((p - a).dot(ab)) / l2).clamp(0.0, 1.0);
    (p - (a + ab * t)).length()
}

pub fn dist_poly(p: Point, poly: &[Point]) -> f32 {
    poly.windows(2).map(|w| dist_seg(p, w[0], w[1])).fold(f32::MAX, f32::min)
}

/// Does the segment `p`–`q` cross the rectangle? (Liang–Barsky)
pub fn seg_hits_rect(p: Point, q: Point, r: Rect) -> bool {
    let d = q - p;
    let (mut t0, mut t1) = (0.0f32, 1.0f32);
    for (pp, dd, lo, hi) in [(p.x, d.x, r.min.x, r.max.x), (p.y, d.y, r.min.y, r.max.y)] {
        if dd.abs() < 1e-6 {
            if pp < lo || pp > hi {
                return false;
            }
        } else {
            let (mut a, mut b) = ((lo - pp) / dd, (hi - pp) / dd);
            if a > b {
                std::mem::swap(&mut a, &mut b);
            }
            t0 = t0.max(a);
            t1 = t1.min(b);
            if t0 > t1 {
                return false;
            }
        }
    }
    true
}

fn length(poly: &[Point]) -> f32 {
    poly.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

fn curve(a: Point, b: Point, hint: Option<Point>) -> Vec<Point> {
    let mid = a + (b - a) * 0.5;
    let ctrl = match hint {
        // the curve passes through the hint (quadratic Bézier: B(½) = ¼a + ½c + ¼b)
        Some(h) if dist_seg(h, a, b) > 4.0 => h + (h - mid),
        _ => {
            let d = b - a;
            mid + Point::new(-d.y, d.x) * 0.18
        }
    };
    (0..=18)
        .map(|i| {
            let t = i as f32 / 18.0;
            let u = 1.0 - t;
            Point::new(u * u * a.x + 2.0 * u * t * ctrl.x + t * t * b.x, u * u * a.y + 2.0 * u * t * ctrl.y + t * t * b.y)
        })
        .collect()
}

/// Route from `a` to `b` (screen coordinates). `hint` is the reaction marker the line should pass,
/// `obstacles` the rectangles of all elements (used by [`Mode::Smart`]).
pub fn route(mode: Mode, a: Point, b: Point, hint: Option<Point>, obstacles: &[Rect]) -> Vec<Point> {
    let straight = vec![a, b];
    if mode == Mode::Straight || (mode != Mode::Curved && ((a.x - b.x).abs() < 3.0 || (a.y - b.y).abs() < 3.0)) {
        return straight;
    }
    let hv = vec![a, Point::new(b.x, a.y), b];
    let vh = vec![a, Point::new(a.x, b.y), b];
    let mx = hint.map(|h| h.x.clamp(a.x.min(b.x), a.x.max(b.x))).unwrap_or((a.x + b.x) / 2.0);
    let my = hint.map(|h| h.y.clamp(a.y.min(b.y), a.y.max(b.y))).unwrap_or((a.y + b.y) / 2.0);
    let zh = vec![a, Point::new(mx, a.y), Point::new(mx, b.y), b];
    let zv = vec![a, Point::new(a.x, my), Point::new(b.x, my), b];
    match mode {
        Mode::Straight => straight,
        Mode::ElbowHV => hv,
        Mode::ElbowVH => vh,
        Mode::ZHorizontal => zh,
        Mode::ZVertical => zv,
        Mode::Curved => curve(a, b, hint),
        Mode::Auto => {
            let Some(h) = hint else { return straight };
            let mut best = (dist_poly(h, &straight) * 1.6, straight);
            for c in [hv, vh] {
                let d = dist_poly(h, &c);
                if d < best.0 {
                    best = (d, c);
                }
            }
            best.1
        }
        Mode::Smart => {
            // elements the line starts or ends in do not count as obstacles
            let obs: Vec<Rect> = obstacles.iter().copied().filter(|r| !r.expand(1.0).contains(a) && !r.expand(1.0).contains(b)).collect();
            let cost = |poly: &Vec<Point>| -> f32 {
                let hits = poly.windows(2).map(|w| obs.iter().filter(|r| seg_hits_rect(w[0], w[1], r.shrink(1.0))).count()).sum::<usize>() as f32;
                let bends = (poly.len() - 2) as f32;
                hits * 1000.0 + length(poly) + bends * 25.0 + hint.map(|h| dist_poly(h, poly) * 0.6).unwrap_or(0.0)
            };
            let mut cands = vec![straight, hv, vh, zh, zv];
            cands.sort_by(|x, y| cost(x).total_cmp(&cost(y)));
            cands.swap_remove(0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn modes_produce_expected_shapes() {
        let (a, b) = (Point::new(0.0, 0.0), Point::new(100.0, 60.0));
        assert_eq!(route(Mode::Straight, a, b, None, &[]).len(), 2);
        assert_eq!(route(Mode::ElbowHV, a, b, None, &[]), vec![a, Point::new(100.0, 0.0), b]);
        assert_eq!(route(Mode::ElbowVH, a, b, None, &[]), vec![a, Point::new(0.0, 60.0), b]);
        assert_eq!(route(Mode::ZHorizontal, a, b, None, &[]).len(), 4);
        assert!(route(Mode::Curved, a, b, None, &[]).len() > 10);
        // an element sitting on the straight line and on the H-V elbow: the V-H elbow must win
        let block = Rect::from_center_size(Point::new(50.0, 30.0), Point::splat(10.0));
        let block2 = Rect::from_center_size(Point::new(60.0, 0.0), Point::splat(10.0));
        let r = route(Mode::Smart, a, b, None, &[block, block2]);
        assert!(r.windows(2).all(|w| !seg_hits_rect(w[0], w[1], block) && !seg_hits_rect(w[0], w[1], block2)));
    }
}
