//! Metatool, elementary modes, layout, routing, palettes and styles (0.8).

use pathwaykit::efm::{compute, EfmOptions};
use pathwaykit::geom::{Point, Rect};
use pathwaykit::layout::{align, auto_layout, ekey, flow_is_vertical, rkey};
use pathwaykit::palette::Palette;
use pathwaykit::routing::{route, Mode};
use pathwaykit::{detect_format, read_str, write_string, Format};

const EXAMPLE: &str = include_str!("data/metatool_example.dat");

#[test]
fn metatool_is_detected_read_and_written_like_any_format() {
    assert_eq!(detect_format(EXAMPLE).unwrap(), Format::Metatool);
    let p = read_str(EXAMPLE).unwrap();
    assert_eq!(p.reactions.len(), 24);
    let text = write_string(&p, Format::Metatool).unwrap();
    assert_eq!(detect_format(&text).unwrap(), Format::Metatool);
    let q = read_str(&text).unwrap();
    assert_eq!((q.reactions.len(), q.entities.len()), (p.reactions.len(), p.entities.len()));
    // other formats work on the same model
    let sbml = write_string(&p, Format::Sbml).unwrap();
    assert_eq!(read_str(&sbml).unwrap().reactions.len(), 24);
}

#[test]
fn elementary_modes_of_the_example_are_steady_and_minimal() {
    let p = read_str(EXAMPLE).unwrap();
    let r = compute(&p, &EfmOptions::default()).unwrap();
    assert!(r.modes.len() > 10);
    let sup: Vec<Vec<bool>> = r.modes.iter().map(|v| v.iter().map(|x| *x != 0.0).collect()).collect();
    for (i, a) in sup.iter().enumerate() {
        for (j, b) in sup.iter().enumerate() {
            assert!(i == j || !a.iter().zip(b).all(|(x, y)| !x || *y), "mode {i} is contained in mode {j}");
        }
    }
}

#[test]
fn cyclic_networks_get_a_spread_out_layout_and_can_be_rotated() {
    let p = read_str(EXAMPLE).unwrap();
    let mut l = auto_layout(&p);
    assert_eq!(l.len(), p.entities.len() + p.reactions.len());
    let xs: Vec<f32> = l.values().map(|q| q.x).collect();
    let (min, max) = xs.iter().fold((f32::MAX, f32::MIN), |a, x| (a.0.min(*x), a.1.max(*x)));
    assert!(max - min > 200.0, "layout collapsed");
    assert!(l.contains_key(&ekey("Pyr")) && l.contains_key(&rkey("Pyk")));
    let v = flow_is_vertical(&p, &l);
    assert!(align(&p, &mut l, !v), "a rotation is needed");
    assert_eq!(flow_is_vertical(&p, &l), !v);
    assert!(!align(&p, &mut l, !v), "already aligned");
}

#[test]
fn routing_modes_and_palettes() {
    let (a, b) = (Point::new(0.0, 0.0), Point::new(80.0, 40.0));
    for m in Mode::ALL {
        let r = route(m, a, b, Some(Point::new(40.0, 20.0)), &[Rect::from_center_size(Point::new(40.0, 20.0), Point::splat(6.0))]);
        assert!(r.len() >= 2 && r[0] == a && *r.last().unwrap() == b, "{m:?}");
        assert_eq!(Mode::parse(m.key()), Some(m));
    }
    for p in Palette::ALL {
        assert_eq!(Palette::find(p.key()), Some(p));
        let _ = p.reaction();
    }
}
