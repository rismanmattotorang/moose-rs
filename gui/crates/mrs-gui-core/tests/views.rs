// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Fields, drawing, curves, progress, studies and forms.

use mrs_gui_core::camera::{Camera, View};
use mrs_gui_core::chart::{Chart, Series, Table, reduce, ticks};
use mrs_gui_core::colour::{ColourMap, Scale};
use mrs_gui_core::document::Document;
use mrs_gui_core::field::{Clip, On, Request, Results, Scene};
use mrs_gui_core::form::{Entry, Form};
use mrs_gui_core::progress::{Progress, plain};
use mrs_gui_core::render::{Style, render};
use mrs_gui_core::study::{Study, Sweep, values};
use mrs_io::Exodus;
use mrs_mesh::{ElemType, Mesh};

/// A unit cube of `n`^3 cells with nodal `x`, `v_x`, `v_y`, `v_z` and elemental `e`, two times.
fn cube(n: usize) -> Results {
    let mut m = Mesh::new(3);
    let k = n + 1;
    for z in 0..k {
        for y in 0..k {
            for x in 0..k {
                m.nodes.push([x, y, z].map(|v| v as f64 / n as f64));
            }
        }
    }
    let at = |x: usize, y: usize, z: usize| (x + k * (y + k * z)) as u32;
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let c = [
                    at(x, y, z),
                    at(x + 1, y, z),
                    at(x + 1, y + 1, z),
                    at(x, y + 1, z),
                    at(x, y, z + 1),
                    at(x + 1, y, z + 1),
                    at(x + 1, y + 1, z + 1),
                    at(x, y + 1, z + 1),
                ];
                m.add_elem(ElemType::Hex8, &c, i32::from(x >= n / 2));
            }
        }
    }
    m.side_sets.insert(7, vec![(0, 0), (0, 1)]);
    m.node_sets.insert(8, vec![0, 1]);
    let (mut f, _) = Exodus::from_mesh(&m);
    let x: Vec<f64> = m.nodes.iter().map(|p| p[0]).collect();
    let ones = vec![1.0; x.len()];
    let twice: Vec<f64> = x.iter().map(|v| 2.0 * v).collect();
    f.results.times = vec![0.0, 1.0];
    f.results.nodal_names = ["x", "v_x", "v_y", "v_z"].map(String::from).to_vec();
    f.results.nodal = vec![vec![x, twice]];
    f.results
        .nodal
        .extend((0..3).map(|_| vec![ones.clone(), ones.clone()]));
    f.results.elem_names = vec!["e".into()];
    let e = f
        .blocks
        .iter()
        .map(|b| vec![vec![b.id as f64; b.n_elems()]; 2])
        .collect();
    f.results.elem = vec![e];
    Results::new(f).unwrap()
}

fn area(s: &Scene) -> f64 {
    let p = |i: u32| s.points[i as usize].map(f64::from);
    let one = |t: &[u32; 3]| {
        let [a, b, c] = t.map(p);
        let (u, v): ([f64; 3], [f64; 3]) = (
            std::array::from_fn(|k| b[k] - a[k]),
            std::array::from_fn(|k| c[k] - a[k]),
        );
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        0.5 * n.iter().map(|x| x * x).sum::<f64>().sqrt()
    };
    s.triangles.iter().map(one).sum()
}

fn ask(name: &str) -> Request {
    Request {
        variable: Some(name.into()),
        ..Request::default()
    }
}

#[test]
fn contents_list_vectors_and_sets() {
    let c = cube(4).contents();
    let names: Vec<&str> = c.variables.iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["|v|", "x", "v_x", "v_y", "v_z", "e"]);
    assert_eq!((c.nodes, c.elements, c.dim), (125, 64, 3));
    assert_eq!(
        (c.blocks.len(), c.side_sets.len(), c.node_sets.len()),
        (2, 1, 1)
    );
}

#[test]
fn surface_cuts_and_level_surfaces_have_the_right_area() {
    let r = cube(4);
    let s = r.scene(&ask("x"));
    assert!((area(&s) - 6.0).abs() < 1e-5);
    assert_eq!((s.range, s.range_all), ([0.0, 1.0], [0.0, 2.0]));
    // four sides of a prism, both ends of it
    let clip = |axis, at, flip| Request {
        clip: Some(Clip { axis, at, flip }),
        ..ask("x")
    };
    for (axis, at, flip, want) in [
        (0, 0.3, false, 4.0 * 0.3 + 2.0),
        (0, 0.3, true, 4.0 * 0.7 + 2.0),
        (1, 0.5, false, 4.0),
        (2, 0.9, false, 4.0 * 0.9 + 2.0),
    ] {
        let s = r.scene(&clip(axis, at, flip));
        if at == 0.5 {
            // the plane lies on sides of cells; which side draws the end does not matter
            assert!(area(&s) > 2.9, "{}", area(&s));
        } else {
            assert!(
                (area(&s) - want).abs() < 1e-4,
                "{axis} {at}: {} {want}",
                area(&s)
            );
        }
        // the values on the cut are those of the field
        for (p, v) in s.points.iter().zip(&s.values) {
            assert!((p[0] - v).abs() < 1e-5);
        }
    }
    let s = r.scene(&Request {
        surfaces: 2,
        ..ask("x")
    });
    // two squares without the skin, and the box around them
    assert!((area(&s) - 2.0).abs() < 1e-4, "{}", area(&s));
    assert_eq!(s.edges.len(), 12);
    // each line runs around the four sides of the cube
    let length = |s: &Scene| -> f32 {
        let far = |a: [f32; 3], b: [f32; 3]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f32>();
        let ends = |l: &[u32; 2]| far(s.points[l[0] as usize], s.points[l[1] as usize]).sqrt();
        s.contours.iter().map(ends).sum()
    };
    let lines = Request {
        contours: 2,
        ..ask("x")
    };
    let s = r.scene(&lines);
    assert!((area(&s) - 6.0).abs() < 1e-4, "{}", area(&s));
    assert!((length(&s) - 8.0).abs() < 1e-3, "{}", length(&s));
    // on a cut they run around the part that stays
    let s = r.scene(&Request {
        clip: Some(Clip {
            axis: 1,
            at: 0.4,
            flip: false,
        }),
        ..lines
    });
    assert!((length(&s) - 2.0 * 2.8).abs() < 1e-3, "{}", length(&s));
}

#[test]
fn a_hidden_block_shows_what_it_covered() {
    let r = cube(4);
    let s = r.scene(&Request {
        hidden_blocks: vec![1],
        ..ask("e")
    });
    assert!((area(&s) - 4.0).abs() < 1e-5, "{}", area(&s));
    assert!(s.values.iter().all(|&v| v == 0.0));
}

#[test]
fn sets_and_displacements_are_drawn() {
    let r = cube(2);
    let s = r.scene(&Request {
        side_sets: vec![7],
        node_sets: vec![8],
        ..Request::default()
    });
    assert_eq!((s.marked.len(), s.dots.len()), (8, 2));
    assert!(s.values.iter().all(|v| v.is_nan()));
}

#[test]
fn histories_and_differences() {
    let r = cube(2);
    assert_eq!(r.history("x", On::Nodes, 2), [[0.0, 1.0], [1.0, 2.0]]);
    assert_eq!(r.history("nothing", On::Nodes, 2), [] as [[f64; 2]; 0]);
    assert!(r.difference(&r).unwrap().iter().all(|d| d.1 == 0.0));
    assert!(r.difference(&cube(3)).is_err());
}

#[test]
fn scenes_survive_the_transport_and_bad_bytes_are_refused() {
    let r = cube(3);
    let q = Request {
        side_sets: vec![7],
        node_sets: vec![8],
        contours: 3,
        ..ask("x")
    };
    let s = r.scene(&q);
    let bytes = s.to_bytes();
    assert_eq!(Scene::from_bytes(&bytes), Some(s.clone()));
    assert_eq!(Scene::from_bytes(&bytes[..bytes.len() - 4]), None);
    assert_eq!(Scene::from_bytes(b"something else"), None);
    let mut wrong = s;
    wrong.triangles[0][0] = 1_000_000;
    assert_eq!(Scene::from_bytes(&wrong.to_bytes()), None);
    // counts that do not fit into memory
    let mut huge = bytes;
    huge[8..32].fill(0xff);
    assert_eq!(Scene::from_bytes(&huge), None);
}

#[test]
fn drawing_covers_the_solid_and_picks_the_right_point() {
    let r = cube(4);
    let s = r.scene(&ask("x"));
    let c = Camera::fit(s.bounds, View::Xy, 1.5);
    let style = Style {
        scale: Scale {
            min: 0.0,
            max: 1.0,
            ..Scale::default()
        },
        edges: false,
        ..Style::default()
    };
    let img = render(&s, &c, &style, 300, 200);
    let back = style.background;
    let covered = (img.pixels.chunks(4)).filter(|p| p[..3] != back).count() as f64;
    // the square is 200 / 1.12 pixels high
    let want = (200.0f64 / 1.12).powi(2);
    assert!((covered / want - 1.0).abs() < 0.02, "{covered} {want}");
    // no gaps between triangles
    for y in 20..180 {
        for x in 70..230 {
            assert_ne!(img.pixels[4 * (y * 300 + x)..][..3], back, "{x} {y}");
        }
    }
    let p = img.pick(&s, &c, 150.0, 100.0).unwrap();
    assert!((p.value.unwrap() - 0.5).abs() < 0.01, "{p:?}");
    assert!((p.point[2] - 1.0).abs() < 1e-5, "the nearest side is seen");
    assert_eq!(img.pick(&s, &c, 1.0, 1.0), None);
    assert_eq!(img.pick(&s, &c, -5.0, 1e9), None);
    assert!(img.to_png().starts_with(b"\x89PNG"));

    // the value is x, so along a level line it grows like the distance, and it ends at the sides
    let line = img.along(&s, &c, [10.0, 100.0], [290.0, 100.0]);
    let inside: Vec<_> = line.iter().filter(|p| p[1].is_finite()).collect();
    assert!(line[0][1].is_nan() && line[line.len() - 1][1].is_nan());
    let (a, b) = (inside[0], inside[inside.len() - 1]);
    assert!(a[1] < 0.01 && b[1] > 0.99, "{a:?} {b:?}");
    for p in &inside {
        assert!(((p[1] - a[1]) - (p[0] - a[0])).abs() < 0.01, "{p:?}");
    }
    assert_eq!(img.along(&s, &c, [5.0, 5.0], [5.0, 5.0]).len(), 2);
    assert!(img.along(&s, &c, [f32::NAN, 5.0], [5.0, 5.0]).is_empty());
}

#[test]
fn drawing_survives_odd_views() {
    let r = cube(2);
    let s = r.scene(&ask("x"));
    let mut c = Camera::fit(s.bounds, View::Corner, 1.0);
    for _ in 0..200 {
        c.turn(0.13, 0.07);
    }
    for i in 0..3 {
        for j in 0..3 {
            let d = mrs_gui_core::camera::dot(c.axes[i], c.axes[j]);
            assert!((d - f32::from(i == j)).abs() < 1e-5);
        }
    }
    c.zoom(1e-3, 0.2, 0.1);
    render(&s, &c, &Style::default(), 50, 40);
    c.half_height = 1e-19;
    render(&s, &c, &Style::default(), 50, 40);
    render(
        &Scene::default(),
        &Camera::default(),
        &Style::default(),
        0,
        0,
    );
}

#[test]
fn zoom_keeps_the_point_under_the_pointer() {
    let mut c = Camera::fit([[0.0; 3], [1.0; 3]], View::Corner, 1.0);
    let p = [0.3, 0.8, 0.1];
    let before = c.project(p, 100.0, 100.0);
    c.zoom(0.5, before[0] / 100.0 - 0.5, before[1] / 100.0 - 0.5);
    let after = c.project(p, 100.0, 100.0);
    assert!((before[0] - after[0]).abs() < 1e-3 && (before[1] - after[1]).abs() < 1e-3);
}

#[test]
fn colours_follow_the_scale() {
    let mut s = Scale {
        min: 1.0,
        max: 100.0,
        log: true,
        ..Scale::default()
    };
    assert!((s.place(10.0) - 0.5).abs() < 1e-6);
    assert!((s.value(0.5) - 10.0).abs() < 1e-9);
    assert_eq!(s.colour_at(0.0), ColourMap::Viridis.at(0.0));
    s.reverse = true;
    assert_eq!(s.colour_at(0.0), ColourMap::Viridis.at(1.0));
    s.bands = 2;
    assert_eq!(s.colour_at(0.1), s.colour_at(0.4));
    assert_ne!(s.colour_at(0.4), s.colour_at(0.6));
    s.min = -1.0;
    assert!(!s.is_log());
}

/// U3 of `SPECS.md`: one spike in a million points stays visible at every width.
#[test]
fn a_spike_survives_the_reduction() {
    let mut p: Vec<[f64; 2]> = (0..1_000_000).map(|i| [f64::from(i), 1.0]).collect();
    p[617_283][1] = 9.0;
    p[300_000][1] = -4.0;
    for w in [50, 333, 1200] {
        let r = reduce(&p, (0.0, 999_999.0), w);
        assert!(r.len() <= 4 * (w + 1), "{}", r.len());
        assert!(r.contains(&[617_283.0, 9.0]) && r.contains(&[300_000.0, -4.0]));
    }
}

#[test]
fn charts_are_laid_out() {
    let mut c = Chart {
        x_label: "a < b".into(),
        series: vec![Series {
            name: "r".into(),
            points: vec![[0.0, 1e-3], [1.0, f64::NAN], [2.0, 10.0], [3.0, 0.0]],
        }],
        log_y: true,
        ..Chart::default()
    };
    let p = c.layout(400.0, 200.0);
    // the missing value parts the curve, zero is not on a logarithmic axis
    assert_eq!(p.lines.len(), 2);
    assert_eq!(p.y_range, (1e-3, 10.0));
    assert_eq!(p.y_ticks.first().map(|t| t.label.as_str()), Some("0.001"));
    let svg = c.to_svg(400.0, 200.0);
    assert!(svg.contains("a &lt; b") && svg.ends_with("</svg>\n"));
    c.log_y = false;
    let p = c.layout(400.0, 200.0);
    let near = c.nearest(&p, p.x(1.9));
    assert_eq!(near, [(0, [2.0, 10.0])]);
    assert!(Chart::default().layout(10.0, 10.0).lines.is_empty());
}

#[test]
fn marks_are_round() {
    assert_eq!(ticks(0.0, 10.0, 5), [0.0, 2.0, 4.0, 6.0, 8.0, 10.0]);
    assert_eq!(ticks(1.0, 1.0, 5), [1.0]);
    assert_eq!(ticks(0.0, f64::INFINITY, 5), [0.0]);
}

#[test]
fn tables_are_read_while_they_are_written() {
    let t = Table::parse("time,a\n0,1\n1,2\n2");
    assert_eq!((t.rows(), t.column("a")), (2, Some(&[1.0, 2.0][..])));
    assert_eq!(Table::parse(&t.to_csv()), t);
    assert_eq!(Table::parse(""), Table::default());
    let t = Table::parse("T,id,x,y\n5,0,0,0\n6,1,1,0\n");
    assert_eq!(t.names[t.default_x()], "x");
}

#[test]
fn the_output_of_a_run_is_understood() {
    let mut p = Progress::new(Some(4));
    let text = "\nTime Step 1, time = 10, dt = 10\n 0 Nonlinear |R| = \u{1b}[32m7.3e+02\u{1b}[39m\n      0 Linear |R| = 7.3e+02\n      1 Linear |R| = 3.5e-12\n 1 Nonlinear |R| = 6.4e-11\n Solve Converged!\n\nTime Step 2, time = 20, dt = 10\n 0 Nonlinear |R| = 5e+02\n Solve Did NOT Converge!\n 0 Nonlinear |R| = 4e+02\n";
    text.lines().for_each(|l| p.read(l));
    assert_eq!(p.solves.len(), 3);
    assert_eq!(p.solves[0].nonlinear, [7.3e2, 6.4e-11]);
    assert_eq!((p.solves[0].time, p.solves[0].dt), (10.0, 10.0));
    assert_eq!(p.solves[0].linear, [1, 0]);
    assert_eq!(p.solves[0].converged, Some(true));
    assert_eq!(p.solves[1].converged, Some(false));
    assert_eq!((p.step(), p.fraction()), (2, Some(0.5)));
    assert_eq!(p.residuals().len(), 4);
    "\n*** ERROR ***\ninput.i:3.4: wrong\nsecond\n\nmore"
        .lines()
        .for_each(|l| p.read(l));
    assert_eq!(p.error.as_deref(), Some("input.i:3.4: wrong\nsecond"));
    assert_eq!(plain("a\u{1b}[1;31mb\u{1b}[0m"), "ab");
}

#[test]
fn studies_combine_values() {
    assert_eq!(values("1 2, 5").unwrap(), ["1", "2", "5"]);
    assert_eq!(values("0:1:3").unwrap(), ["0", "0.5", "1"]);
    assert_eq!(values("1:100:3 log").unwrap(), ["1", "10", "100"]);
    for wrong in ["", "0:1:x", "a:1:3", "0:1:3 log", "0:1:100000"] {
        assert!(values(wrong).is_err(), "{wrong}");
    }
    let sweep = |p: &str, v: &str| Sweep {
        path: p.into(),
        values: values(v).unwrap(),
    };
    let mut s = Study {
        sweeps: vec![sweep("a", "1 2"), sweep("b", "3 4 5")],
        together: false,
    };
    let c = s.cases().unwrap();
    assert_eq!(c.len(), 6);
    assert_eq!(
        (&c[0], &c[1]),
        (&vec!["1".into(), "3".into()], &vec!["1".into(), "4".into()])
    );
    s.together = true;
    assert!(s.cases().is_err());
    s.sweeps[0] = sweep("a", "1 2 3");
    assert_eq!(s.cases().unwrap().len(), 3);
    assert!(Study::default().cases().is_err());
}

#[test]
fn forms_keep_their_limits() {
    let mut d = Document::new("[BCs]\n  [a]\n    value = 1 # K\n  []\n[]\n");
    let mut f = Form::default();
    f.toggle("BCs/a/value");
    assert_eq!(f.entries[0].label, "a value");
    f.entries[0] = Entry {
        min: Some(0.0),
        max: Some(10.0),
        unit: "K".into(),
        ..f.entries[0].clone()
    };
    f.apply(&mut d, "BCs/a/value", "5").unwrap();
    assert!(d.text().contains("value = 5 # K"));
    assert_eq!(
        f.apply(&mut d, "BCs/a/value", "11").unwrap_err(),
        "a value: at most 10 K"
    );
    assert!(f.apply(&mut d, "BCs/a/value", "x").is_err());
    assert!(f.apply(&mut d, "Mesh/nx", "1").is_err());
    assert_eq!(Form::parse(&f.to_text()).unwrap(), f);
    f.toggle("BCs/a/value");
    assert!(f.entries.is_empty());
}
