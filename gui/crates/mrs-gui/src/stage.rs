// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The graphics: the mesh and the fields of a result file, with everything that changes the view.

use crate::backend::Backend;
use crate::icons::{Logo, logo};
use crate::plot::{draw_line, hue, write};
use gpui_kit::TestSupportExt as _;
use gpui_kit::assets::IconName;
use gpui_kit::component::button::{Button, ButtonVariants as _};
use gpui_kit::component::menu::{DropdownMenu as _, PopupMenuItem};
use gpui_kit::component::slider::{Slider, SliderEvent, SliderState};
use gpui_kit::component::{ActiveTheme as _, Selectable as _, Sizable as _};
use gpui_kit::prelude::FluentBuilder as _;
use gpui_kit::*;
use mrs_gui_core::camera::{Camera, View};
use mrs_gui_core::chart::label;
use mrs_gui_core::colour::ColourMap;
use mrs_gui_core::field::{Clip, Contents, On, Request, Scene};
use mrs_gui_core::protocol::{Answer, Ask};
use mrs_gui_core::render::{Image, Picked, Style, render};
use std::cell::Cell;
use std::rc::Rc;
use std::sync::Arc;
use std::time::Duration;

/// Something for the rest of the workbench.
pub enum StageEvent {
    /// The history of a variable at a picked place.
    History {
        name: String,
        points: Vec<[f64; 2]>,
    },
    /// Values along a line that the user drew.
    Line {
        name: String,
        points: Vec<[f64; 2]>,
    },
    Problem(String),
}
impl EventEmitter<StageEvent> for Stage {}

pub struct Stage {
    backend: Rc<dyn Backend>,
    pub file: Option<String>,
    pub contents: Contents,
    pub request: Request,
    pub style: Style,
    /// Colours cover the range of all times, not of the one shown.
    pub all_times: bool,
    pub camera: Camera,
    pub scene: Rc<Scene>,
    image: Option<Arc<RenderImage>>,
    drawn: Option<Image>,
    drawn_size: (usize, usize),
    bounds: Rc<Cell<Bounds<Pixels>>>,
    dirty: bool,
    asking: bool,
    again: bool,
    playing: bool,
    /// Last place of the pointer while a button is down, and whether it moved.
    drag: Option<(Point<Pixels>, bool)>,
    pub picked: Option<Picked>,
    /// A drag draws a line for a plot instead of moving the view.
    pub ruler: bool,
    line: Option<[Point<Pixels>; 2]>,
    time: Entity<SliderState>,
    cut: Entity<SliderState>,
    _events: Vec<Subscription>,
}

const VIEWS: [(&str, View); 7] = [
    ("From the corner", View::Corner),
    ("x-y plane, from +z", View::Xy),
    ("x-y plane, from -z", View::XyBack),
    ("x-z plane, from -y", View::Xz),
    ("x-z plane, from +y", View::XzBack),
    ("y-z plane, from +x", View::Yz),
    ("y-z plane, from -x", View::YzBack),
];

impl Stage {
    pub fn new(backend: Rc<dyn Backend>, window: &mut Window, cx: &mut Context<Self>) -> Self {
        let time = cx.new(|_| SliderState::new().min(0.).max(1.).step(1.));
        let cut = cx.new(|_| {
            SliderState::new()
                .min(0.)
                .max(1.)
                .step(0.005)
                .default_value(0.5)
        });
        let events = vec![
            cx.subscribe_in(&time, window, |this, _, e: &SliderEvent, window, cx| {
                if let SliderEvent::Change(v) = e {
                    this.playing = false;
                    this.go_to(v.start().round() as usize, window, cx);
                }
            }),
            cx.subscribe_in(&cut, window, |this, _, e: &SliderEvent, window, cx| {
                if let (SliderEvent::Change(v), Some(c)) = (e, &mut this.request.clip) {
                    c.at = f64::from(v.start());
                    this.fetch(window, cx);
                }
            }),
        ];
        Self {
            backend,
            file: None,
            contents: Contents::default(),
            request: Request::default(),
            style: Style::default(),
            all_times: false,
            camera: Camera::default(),
            scene: Rc::default(),
            image: None,
            drawn: None,
            drawn_size: (0, 0),
            bounds: Rc::default(),
            ruler: false,
            line: None,
            dirty: true,
            asking: false,
            again: false,
            playing: false,
            drag: None,
            picked: None,
            time,
            cut,
            _events: events,
        }
    }

    pub fn set_backend(&mut self, backend: Rc<dyn Backend>, cx: &mut Context<Self>) {
        self.backend = backend;
        self.file = None;
        self.contents = Contents::default();
        self.scene = Rc::default();
        self.dirty = true;
        cx.notify();
    }

    fn aspect(&self) -> f32 {
        let s = self.bounds.get().size;
        if s.height > px(0.) {
            s.width / s.height
        } else {
            1.5
        }
    }

    /// Shows a file. What is shown of the same file before stays; the newest time is taken if
    /// the last one was shown.
    pub fn load(&mut self, file: String, window: &mut Window, cx: &mut Context<Self>) {
        let answer = self.backend.ask(Ask::Contents { file: file.clone() });
        cx.spawn_in(window, async move |this, cx| {
            let answer = answer.await;
            this.update_in(cx, |this, window, cx| match answer {
                Ok(Answer::Contents(c)) => this.take(file, c, window, cx),
                Ok(_) => {}
                Err(e) => cx.emit(StageEvent::Problem(e)),
            })
            .ok();
        })
        .detach();
    }

    fn take(&mut self, file: String, c: Contents, window: &mut Window, cx: &mut Context<Self>) {
        let same = self.file.as_deref() == Some(&file);
        let at_end = self.request.step + 1 >= self.contents.times.len();
        let has = |n: &String| c.variables.iter().any(|v| v.name == *n);
        if !same || !self.request.variable.as_ref().is_some_and(has) {
            self.request.variable = c.variables.first().map(|v| v.name.clone());
        }
        if !same {
            self.request.hidden_blocks.clear();
            self.request.side_sets.clear();
            self.request.node_sets.clear();
            self.picked = None;
        }
        // another geometry gets a view that fits; the next result of a study keeps the view
        let refit = self.file.is_none() || self.contents.bounds != c.bounds;
        let last = c.times.len().saturating_sub(1);
        if !same || at_end {
            self.request.step = last;
        }
        self.request.step = self.request.step.min(last);
        if refit {
            let view = if c.dim == 3 { View::Corner } else { View::Xy };
            self.camera = Camera::fit(c.bounds, view, self.aspect());
        }
        (self.file, self.contents) = (Some(file), c);
        let step = self.request.step as f32;
        self.time.update(cx, |t, cx| {
            t.set_max(last.max(1) as f32, window, cx);
            t.set_value(step, window, cx);
        });
        self.fetch(window, cx);
    }

    /// Gets the scene for the present request. While one is on the way, further changes wait and
    /// only the last of them is asked for.
    pub fn fetch(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(file) = self.file.clone() else {
            return;
        };
        if self.asking {
            self.again = true;
            return;
        }
        self.asking = true;
        let answer = self.backend.scene(file, self.request.clone());
        cx.spawn_in(window, async move |this, cx| {
            let answer = answer.await;
            this.update_in(cx, |this, window, cx| {
                this.asking = false;
                match answer {
                    Ok(s) => {
                        this.scene = Rc::new(s);
                        this.scale();
                    }
                    Err(e) => cx.emit(StageEvent::Problem(e)),
                }
                if std::mem::take(&mut this.again) {
                    this.fetch(window, cx);
                }
                cx.notify();
            })
            .ok();
        })
        .detach();
        cx.notify();
    }

    fn scale(&mut self) {
        let r = if self.all_times {
            self.scene.range_all
        } else {
            self.scene.range
        };
        (self.style.scale.min, self.style.scale.max) = (r[0], r[1]);
        self.dirty = true;
    }

    pub fn go_to(&mut self, step: usize, window: &mut Window, cx: &mut Context<Self>) {
        let step = step.min(self.contents.times.len().saturating_sub(1));
        if step != self.request.step {
            self.request.step = step;
            self.time
                .update(cx, |t, cx| t.set_value(step as f32, window, cx));
            self.fetch(window, cx);
        }
    }

    pub fn play(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.playing = !self.playing;
        cx.notify();
        if !self.playing {
            return;
        }
        if self.request.step + 1 >= self.contents.times.len() {
            self.go_to(0, window, cx);
        }
        cx.spawn_in(window, async move |this, cx| {
            loop {
                cx.background_executor()
                    .timer(Duration::from_millis(80))
                    .await;
                let on = this.update_in(cx, |this, window, cx| {
                    if this.playing && !this.asking {
                        if this.request.step + 1 >= this.contents.times.len() {
                            this.playing = false;
                            cx.notify();
                        } else {
                            this.go_to(this.request.step + 1, window, cx);
                        }
                    }
                    this.playing
                });
                if !on.unwrap_or(false) {
                    break;
                }
            }
        })
        .detach();
    }

    pub fn show(&mut self, variable: Option<String>, window: &mut Window, cx: &mut Context<Self>) {
        self.request.variable = variable;
        self.fetch(window, cx);
    }

    pub fn look(&mut self, view: View, cx: &mut Context<Self>) {
        self.camera = Camera::fit(self.scene.bounds, view, self.aspect());
        self.redraw(cx);
    }

    pub fn redraw(&mut self, cx: &mut Context<Self>) {
        // it belongs to the picture that is replaced
        self.line = None;
        self.dirty = true;
        cx.notify();
    }

    pub fn toggle_clip(&mut self, axis: usize, window: &mut Window, cx: &mut Context<Self>) {
        let at = f64::from(self.cut.read(cx).value().start());
        self.request.clip = match self.request.clip {
            Some(c) if c.axis == axis => None,
            Some(c) => Some(Clip { axis, ..c }),
            None => Some(Clip {
                axis,
                at,
                flip: false,
            }),
        };
        self.fetch(window, cx);
    }

    pub fn set_dark(&mut self, dark: bool, cx: &mut Context<Self>) {
        (self.style.background, self.style.line) = if dark {
            ([24, 26, 31], [150, 155, 165])
        } else {
            ([250, 250, 252], [60, 64, 72])
        };
        self.redraw(cx);
    }

    /// The picture as a PNG file, twice as large as on the screen.
    pub fn export(&mut self, cx: &mut Context<Self>) {
        let (w, h) = self.drawn_size;
        if w * h == 0 {
            return;
        }
        let style = Style {
            background: [255, 255, 255],
            line: [60, 64, 72],
            ..self.style.clone()
        };
        let png = render(&self.scene, &self.camera, &style, 2 * w, 2 * h).to_png();
        let name = self.request.variable.as_deref().unwrap_or("mesh");
        self.backend.export(&format!("{name}.png"), png, cx);
    }

    fn pick(&mut self, at: Point<Pixels>, window: &mut Window, cx: &mut Context<Self>) {
        let b = self.bounds.get();
        let q = at - b.origin;
        let s = window.scale_factor();
        self.picked = (self.drawn.as_ref()).and_then(|d| {
            d.pick(
                &self.scene,
                &self.camera,
                f32::from(q.x) * s,
                f32::from(q.y) * s,
            )
        });
        cx.notify();
        let (Some(p), Some(name)) = (self.picked, self.request.variable.clone()) else {
            return;
        };
        // the history of a value in an element exists as it is; that of a nodal one is known
        // at nodes only, so the curve is that of the nearest node
        let Some(v) = self.contents.variables.iter().find(|v| v.name == name) else {
            return;
        };
        if self.contents.times.len() < 2 || v.on != On::Elements {
            return;
        }
        let ask = Ask::History {
            file: self.file.clone().unwrap_or_default(),
            variable: name.clone(),
            on: v.on,
            index: p.element as usize,
        };
        let answer = self.backend.ask(ask);
        cx.spawn(async move |this, cx| {
            if let Ok(Answer::History(points)) = answer.await {
                let name = format!("{name} in element {}", p.element + 1);
                this.update(cx, |_, cx| cx.emit(StageEvent::History { name, points }))
                    .ok();
            }
        })
        .detach();
    }

    /// Reads the values along the line that was drawn.
    pub fn read_line(&mut self, window: &Window, cx: &mut Context<Self>) {
        let (Some(line), Some(d)) = (self.line, &self.drawn) else {
            return;
        };
        let (o, s) = (self.bounds.get().origin, window.scale_factor());
        let at = |p: Point<Pixels>| [f32::from(p.x - o.x) * s, f32::from(p.y - o.y) * s];
        let points = d.along(&self.scene, &self.camera, at(line[0]), at(line[1]));
        let Some(mut name) = self.request.variable.clone() else {
            let m = "Choose a variable before drawing a line".to_string();
            cx.emit(StageEvent::Problem(m));
            return;
        };
        if !points.iter().any(|p| p[1].is_finite()) {
            cx.emit(StageEvent::Problem(
                "The line does not meet the body".into(),
            ));
            return;
        }
        if let Some(t) = self.contents.times.get(self.request.step) {
            name += &format!(" at time {}", label(*t));
        }
        self.ruler = false;
        cx.emit(StageEvent::Line { name, points });
        cx.notify();
    }

    /// Draws the scene if something changed.
    fn draw(&mut self, window: &mut Window) {
        let b = self.bounds.get().size;
        let s = window.scale_factor();
        let (w, h) = (
            (f32::from(b.width) * s) as usize,
            (f32::from(b.height) * s) as usize,
        );
        if w * h == 0 || (!self.dirty && self.drawn_size == (w, h)) {
            return;
        }
        let drawn = render(&self.scene, &self.camera, &self.style, w, h);
        let mut bgra = drawn.pixels.clone();
        (bgra.as_chunks_mut::<4>().0.iter_mut()).for_each(|p| p.swap(0, 2));
        let old = image::RgbaImage::from_raw(w as u32, h as u32, bgra).and_then(|i| {
            let new = Arc::new(RenderImage::new(vec![image::Frame::new(i)]));
            self.image.replace(new)
        });
        if let Some(old) = old {
            // the texture of the last picture would stay in memory
            let _ = window.drop_image(old);
        }
        (self.drawn, self.drawn_size, self.dirty) = (Some(drawn), (w, h), false);
    }

    fn tools(&mut self, cx: &mut Context<Self>) -> impl IntoElement + use<> {
        let me = cx.entity();
        let small = |id: &'static str| Button::new(id).small().ghost();
        let shown = self.request.variable.clone();
        let names: Vec<String> = (self.contents.variables.iter())
            .map(|v| v.name.clone())
            .collect();
        let variable = {
            let (me, shown) = (me.clone(), shown.clone());
            small("stage-variable")
                .label(shown.clone().unwrap_or_else(|| "Mesh only".into()))
                .dropdown_caret(true)
                .tooltip("Variable that colours the surface")
                .dropdown_menu(move |menu, _, _| {
                    let all = std::iter::once(None).chain(names.iter().cloned().map(Some));
                    all.fold(menu.scrollable(true).max_h(px(400.)), |menu, n| {
                        let me = me.clone();
                        let text = n.clone().unwrap_or_else(|| "Mesh only".into());
                        let item = PopupMenuItem::new(text).checked(n == shown);
                        menu.item(item.on_click(move |_, window, cx| {
                            me.update(cx, |s, cx| s.show(n.clone(), window, cx));
                        }))
                    })
                })
        };
        let view = {
            let me = me.clone();
            small("stage-view")
                .icon(IconName::Box)
                .tooltip("Direction of view")
                .dropdown_menu(move |menu, _, _| {
                    VIEWS.iter().fold(menu, |menu, &(name, v)| {
                        let me = me.clone();
                        menu.item(PopupMenuItem::new(name).on_click(move |_, _, cx| {
                            me.update(cx, |s, cx| s.look(v, cx));
                        }))
                    })
                })
        };
        let colours = {
            let (me, now) = (me.clone(), self.style.scale);
            let all = self.all_times;
            small("stage-colours")
                .icon(IconName::Palette)
                .tooltip("Colours")
                .dropdown_menu(move |mut menu, _, _| {
                    for m in ColourMap::ALL {
                        let me = me.clone();
                        let item = PopupMenuItem::new(m.name()).checked(m == now.map);
                        menu = menu.item(item.on_click(move |_, _, cx| {
                            me.update(cx, |s, cx| {
                                s.style.scale.map = m;
                                s.redraw(cx);
                            });
                        }));
                    }
                    menu = menu.separator();
                    let switch = |text: &'static str, on: bool, f: fn(&mut Stage)| {
                        let me = me.clone();
                        let item = PopupMenuItem::new(text).checked(on);
                        item.on_click(move |_, _, cx| {
                            me.update(cx, |s, cx| {
                                f(s);
                                s.scale();
                                cx.notify();
                            });
                        })
                    };
                    menu.item(switch("Reversed", now.reverse, |s| {
                        s.style.scale.reverse = !s.style.scale.reverse;
                    }))
                    .item(switch("Logarithmic", now.log, |s| {
                        s.style.scale.log = !s.style.scale.log;
                    }))
                    .item(switch("Twelve bands", now.bands > 0, |s| {
                        s.style.scale.bands = if s.style.scale.bands > 0 { 0 } else { 12 };
                    }))
                    .item(switch("Range of all times", all, |s| {
                        s.all_times = !s.all_times
                    }))
                })
        };
        let clip = self.request.clip;
        let cuts = {
            let me = me.clone();
            small("stage-clip")
                .icon(IconName::Scissors)
                .selected(clip.is_some())
                .tooltip("Cut the body open")
                .dropdown_menu(move |menu, _, _| {
                    let axis = |a: usize| clip.is_some_and(|c| c.axis == a);
                    let menu = (0..3).fold(menu, |menu, a| {
                        let me = me.clone();
                        let text = format!("Across {}", ["x", "y", "z"][a]);
                        let item = PopupMenuItem::new(text).checked(axis(a));
                        menu.item(item.on_click(move |_, window, cx| {
                            me.update(cx, |s, cx| s.toggle_clip(a, window, cx));
                        }))
                    });
                    let me = me.clone();
                    let flip = PopupMenuItem::new("Show the other half")
                        .checked(clip.is_some_and(|c| c.flip))
                        .disabled(clip.is_none());
                    menu.separator().item(flip.on_click(move |_, window, cx| {
                        me.update(cx, |s, cx| {
                            if let Some(c) = &mut s.request.clip {
                                c.flip = !c.flip;
                            }
                            s.fetch(window, cx);
                        });
                    }))
                })
        };
        let parts = {
            let c = self.contents.clone();
            let q = self.request.clone();
            small("stage-parts")
                .icon(IconName::Layers)
                .tooltip("Blocks, sidesets and nodesets")
                .dropdown_menu(move |mut menu, _, _| {
                    menu = menu.scrollable(true).max_h(px(420.));
                    let groups: [(&str, _, &Vec<i64>, bool, fn(&mut Request) -> &mut Vec<i64>); 3] = [
                        ("Blocks", &c.blocks, &q.hidden_blocks, true, |q| &mut q.hidden_blocks),
                        ("Sidesets", &c.side_sets, &q.side_sets, false, |q| &mut q.side_sets),
                        ("Nodesets", &c.node_sets, &q.node_sets, false, |q| &mut q.node_sets),
                    ];
                    for (title, all, list, hides, of) in groups {
                        if all.is_empty() {
                            continue;
                        }
                        menu = menu.label(title);
                        for n in all {
                            let (me, id) = (me.clone(), n.id);
                            let text = if n.name.is_empty() {
                                format!("{id}  ({})", n.size)
                            } else {
                                format!("{} [{id}]  ({})", n.name, n.size)
                            };
                            let on = list.contains(&id) != hides;
                            let item = PopupMenuItem::new(text).checked(on);
                            menu = menu.item(item.on_click(move |_, window, cx| {
                                me.update(cx, |s, cx| {
                                    let list = of(&mut s.request);
                                    match list.iter().position(|&x| x == id) {
                                        Some(k) => drop(list.remove(k)),
                                        None => list.push(id),
                                    }
                                    s.fetch(window, cx);
                                });
                            }));
                        }
                    }
                    menu
                })
        };
        let contours = self.request.contours;
        div()
            .flex()
            .items_center()
            .gap_1()
            .px_2()
            .py_1()
            .border_b_1()
            .border_color(cx.theme().border)
            .child(variable)
            .child(colours)
            .child(div().w_px().h_4().bg(cx.theme().border))
            .child(view)
            .child(
                small("stage-fit")
                    .icon(IconName::Maximize)
                    .tooltip("Fit into the window")
                    .on_click(cx.listener(|s, _, _, cx| {
                        let a = s.aspect();
                        s.camera.refit(s.scene.bounds, a);
                        s.redraw(cx);
                    })),
            )
            .child(
                small("stage-edges")
                    .icon(IconName::Grid3x3)
                    .selected(self.style.edges)
                    .tooltip("Edges of the elements")
                    .on_click(cx.listener(|s, _, _, cx| {
                        s.style.edges = !s.style.edges;
                        s.redraw(cx);
                    })),
            )
            .child(
                small("stage-contours")
                    .icon(IconName::Spline)
                    .selected(contours > 0)
                    .tooltip("Lines of equal value")
                    .on_click(cx.listener(|s, _, window, cx| {
                        s.request.contours = if s.request.contours > 0 { 0 } else { 10 };
                        s.fetch(window, cx);
                    })),
            )
            .when(self.contents.dim == 3, |d| {
                d.child(
                    small("stage-surfaces")
                        .icon(IconName::Blend)
                        .selected(self.request.surfaces > 0)
                        .tooltip("Surfaces of equal value")
                        .on_click(cx.listener(|s, _, window, cx| {
                            s.request.surfaces = if s.request.surfaces > 0 { 0 } else { 6 };
                            s.fetch(window, cx);
                        })),
                )
            })
            .child(
                small("stage-line")
                    .icon(IconName::Ruler)
                    .selected(self.ruler)
                    .tooltip("Line plot: draw a line across the picture")
                    .on_click(cx.listener(|s, _, _, cx| {
                        s.ruler = !s.ruler;
                        s.line = None;
                        cx.notify();
                    })),
            )
            .child(cuts)
            .child(parts)
            .child(div().flex_1())
            .children(clip.map(|c| {
                div()
                    .flex()
                    .items_center()
                    .gap_2()
                    .w(px(160.))
                    .text_xs()
                    .child(format!("{} cut", ["x", "y", "z"][c.axis]))
                    .child(Slider::new(&self.cut).flex_1())
            }))
            .child(
                small("stage-deform")
                    .label(if self.request.deform == 0. {
                        "Deform off".into()
                    } else {
                        format!("Deform {}x", self.request.deform)
                    })
                    .tooltip("Scale of the displacements disp_x, disp_y, disp_z")
                    .on_click(cx.listener(|s, _, window, cx| {
                        s.request.deform = match s.request.deform {
                            0. => 1.,
                            1. => 10.,
                            10. => 100.,
                            _ => 0.,
                        };
                        s.fetch(window, cx);
                    })),
            )
            .child(
                small("stage-export")
                    .icon(IconName::Download)
                    .tooltip("Save the picture as PNG")
                    .on_click(cx.listener(|s, _, _, cx| s.export(cx))),
            )
    }

    fn times(&self, cx: &mut Context<Self>) -> Option<impl IntoElement + use<>> {
        let n = self.contents.times.len();
        let step = self.request.step;
        let now = self.contents.times.get(step).copied()?;
        (n > 1).then(|| {
            let small = |id: &'static str, i: IconName| Button::new(id).xsmall().ghost().icon(i);
            div()
                .flex()
                .items_center()
                .gap_2()
                .px_3()
                .py_1()
                .border_t_1()
                .border_color(cx.theme().border)
                .text_xs()
                .child(
                    small("stage-back", IconName::SkipBack)
                        .tooltip("One time back")
                        .on_click(cx.listener(|s, _, window, cx| {
                            s.go_to(s.request.step.saturating_sub(1), window, cx);
                        })),
                )
                .child({
                    let icon = if self.playing {
                        IconName::Pause
                    } else {
                        IconName::Play
                    };
                    small("stage-play", icon)
                        .tooltip("Play all times")
                        .on_click(cx.listener(|s, _, window, cx| s.play(window, cx)))
                })
                .child(
                    small("stage-on", IconName::SkipForward)
                        .tooltip("One time on")
                        .on_click(cx.listener(|s, _, window, cx| {
                            s.go_to(s.request.step + 1, window, cx);
                        })),
                )
                .child(Slider::new(&self.time).flex_1().mr_2())
                .child(format!("time {} · {} of {n}", label(now), step + 1))
        })
    }

    fn legend(&self, cx: &App) -> Option<impl IntoElement + use<>> {
        let name = self.request.variable.clone()?;
        let s = self.style.scale;
        if !s.min.is_finite() || !s.max.is_finite() || self.scene.triangles.is_empty() {
            return None;
        }
        const N: usize = 48;
        let bar = (0..N).rev().map(|k| {
            let c = s.colour_at((k as f32 + 0.5) / N as f32);
            div().w(px(14.)).h(px(4.)).bg(hue(c))
        });
        let marks = (0..5).rev().map(|k| label(s.value(f64::from(k) / 4.)));
        let theme = cx.theme();
        Some(
            div()
                .text_xs()
                .text_color(theme.foreground)
                .flex()
                .flex_col()
                .gap_1()
                .child(
                    div()
                        .font_weight(FontWeight::SEMIBOLD)
                        .truncate()
                        .child(name),
                )
                .child(
                    div()
                        .flex()
                        .gap_2()
                        .child(div().flex().flex_col().children(bar))
                        .child(div().flex().flex_col().justify_between().children(marks)),
                ),
        )
    }
}

impl Render for Stage {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        self.draw(window);
        let empty = self.scene.triangles.is_empty() && self.scene.edges.is_empty();
        let theme = cx.theme();
        let muted = theme.muted_foreground;
        let (image, bounds, axes) = (self.image.clone(), self.bounds.clone(), self.camera.axes);
        let line = hue(self.style.line);
        let ruler = self.line.map(|l| (l, hue([214, 60, 60])));
        let me = cx.weak_entity();
        let paint = move |b: Bounds<Pixels>, _: (), window: &mut Window, cx: &mut App| {
            if bounds.replace(b).size != b.size {
                // the picture has the size of the last frame; draw again with the new one
                let me = me.clone();
                window.on_next_frame(move |_, cx| {
                    me.update(cx, |s, cx| s.redraw(cx)).ok();
                });
            }
            if empty {
                return;
            }
            if let Some(i) = image {
                // a picture that the renderer refuses is not shown
                let _ = window.paint_image(b, b, Corners::default(), i, 0, false);
            }
            if let Some(([from, to], c)) = ruler {
                draw_line(from, to, 2., c, window);
            }
            // directions of the axes
            let o = b.origin + point(px(38.), b.size.height - px(38.));
            for (k, c) in [[214, 60, 60], [60, 160, 80], [70, 110, 220]]
                .into_iter()
                .enumerate()
            {
                let (dx, dy) = (axes[0][k], -axes[1][k]);
                let tip = o + point(px(24. * dx), px(24. * dy));
                draw_line(o, tip, 2., hue(c), window);
                let at = o + point(px(32. * dx), px(32. * dy - 7.));
                write(
                    ["x", "y", "z"][k],
                    at,
                    11.,
                    line,
                    TextAlign::Center,
                    window,
                    cx,
                );
            }
        };
        let picked = self.picked.map(|p| {
            let block = (self.contents.blocks.get(p.block as usize)).map_or(String::new(), |b| {
                if b.name.is_empty() {
                    b.id.to_string()
                } else {
                    b.name.clone()
                }
            });
            let v = p
                .value
                .map_or(String::new(), |v| format!("  value {}", label(v)));
            let at = p.point.map(|x| label(f64::from(x))).join(", ");
            format!("({at}){v}  element {}  block {block}", p.element + 1)
        });
        let size = format!(
            "{} nodes · {} elements",
            self.contents.nodes, self.contents.elements
        );
        let hint = if self.file.is_none() {
            "Press Mesh to see the mesh, or Run to solve"
        } else {
            "This file has nothing to draw"
        };
        div()
            .size_full()
            .flex()
            .flex_col()
            .child(self.tools(cx))
            .child(
                div()
                    .id("stage")
                    .role(Role::Image)
                    .aria_label("Graphics")
                    .test_support()
                    .flex_1()
                    .min_h_0()
                    .relative()
                    .overflow_hidden()
                    .bg(hue(self.style.background))
                    .flex()
                    .child(canvas(|_, _, _| (), paint).h_full().flex_1().min_w_0())
                    // the place of the legend is always kept, so that the view does not jump
                    .child(
                        div()
                            .flex_shrink_0()
                            .w(px(92.))
                            .pt_3()
                            .pr_2()
                            .children(self.legend(cx)),
                    )
                    .when(empty, |d| {
                        d.child(
                            div()
                                .absolute()
                                .inset_0()
                                .flex()
                                .flex_col()
                                .gap_3()
                                .items_center()
                                .justify_center()
                                .text_sm()
                                .text_color(muted)
                                .child(img(logo(Logo::Mark)).w(px(112.)).h(px(108.)))
                                .child(hint),
                        )
                    })
                    .when(!empty, |d| {
                        d.child(
                            div()
                                .absolute()
                                .left(px(84.))
                                .bottom_2()
                                .text_xs()
                                .text_color(muted)
                                .child(picked.unwrap_or(size)),
                        )
                    })
                    .on_mouse_down(
                        MouseButton::Left,
                        cx.listener(|s, e: &MouseDownEvent, _, _| {
                            s.drag = Some((e.position, false));
                            s.line = s.ruler.then_some([e.position; 2]);
                        }),
                    )
                    .on_mouse_down(
                        MouseButton::Right,
                        cx.listener(|s, e: &MouseDownEvent, _, _| {
                            s.drag = Some((e.position, true));
                        }),
                    )
                    .on_mouse_move(cx.listener(|s, e: &MouseMoveEvent, _, cx| {
                        let Some((last, moved)) = s.drag else {
                            return;
                        };
                        let Some(button) = e.pressed_button else {
                            s.drag = None;
                            return;
                        };
                        let d = e.position - last;
                        let (dx, dy) = (f32::from(d.x), f32::from(d.y));
                        if !moved && dx.abs() + dy.abs() < 3. {
                            return;
                        }
                        s.drag = Some((e.position, true));
                        if let (true, Some(l)) = (s.ruler, &mut s.line) {
                            l[1] = e.position;
                            cx.notify();
                            return;
                        }
                        let h = f32::from(s.bounds.get().size.height).max(1.);
                        if button == MouseButton::Left && !e.modifiers.shift && s.contents.dim == 3
                        {
                            s.camera.turn(dx / h, dy / h);
                        } else {
                            s.camera.shift(dx / h, dy / h);
                        }
                        s.redraw(cx);
                    }))
                    .on_mouse_up(
                        MouseButton::Left,
                        cx.listener(|s, e: &MouseUpEvent, window, cx| match s.drag.take() {
                            Some((_, false)) => s.pick(e.position, window, cx),
                            Some(_) if s.ruler => s.read_line(window, cx),
                            _ => {}
                        }),
                    )
                    .on_mouse_up(
                        MouseButton::Right,
                        cx.listener(|s, _: &MouseUpEvent, _, _| s.drag = None),
                    )
                    .on_scroll(cx.listener(|s, e: &ScrollEvent, _, cx| {
                        let d = f32::from(e.delta.pixel_delta(px(20.)).y);
                        s.zoom_at((-d * 0.004).exp(), e.position, cx);
                    }))
                    .on_pinch(cx.listener(|s, e: &PinchEvent, _, cx| {
                        s.zoom_at((-e.delta).exp(), e.position, cx);
                    })),
            )
            .children(self.times(cx))
    }
}

impl Stage {
    fn zoom_at(&mut self, factor: f32, at: Point<Pixels>, cx: &mut Context<Self>) {
        let b = self.bounds.get();
        let h = f32::from(b.size.height).max(1.);
        let c = at - b.center();
        (self.camera).zoom(factor, f32::from(c.x) / h, f32::from(c.y) / h);
        self.redraw(cx);
    }
}
