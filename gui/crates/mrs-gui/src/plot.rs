// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! A chart: curves with axes, a legend and the values under the pointer.

use gpui_kit::component::ActiveTheme as _;
use gpui_kit::*;
use mrs_gui_core::chart::{self, Chart};
use std::cell::Cell;
use std::rc::Rc;

pub struct ChartView {
    chart: Rc<Chart>,
    id: &'static str,
    bounds: Rc<Cell<Bounds<Pixels>>>,
    pointer: Option<f32>,
}

pub fn hue([r, g, b]: [u8; 3]) -> Hsla {
    rgb((u32::from(r) << 16) | (u32::from(g) << 8) | u32::from(b)).into()
}

/// Writes one line of text at a place.
pub fn write(
    text: impl Into<SharedString>,
    at: Point<Pixels>,
    size: f32,
    colour: Hsla,
    align: TextAlign,
    window: &mut Window,
    cx: &mut App,
) {
    let text: SharedString = text.into();
    let run = TextRun {
        len: text.len(),
        font: window.text_style().font(),
        color: colour,
        background_color: None,
        underline: None,
        strikethrough: None,
    };
    let line = window
        .text_system()
        .shape_line(text, px(size), &[run], None);
    let shift = match align {
        TextAlign::Center => line.width() * 0.5,
        TextAlign::Right => line.width(),
        _ => px(0.),
    };
    let at = point(at.x - shift, at.y);
    // a failure to draw one label leaves a chart without it
    let _ = line.paint(at, px(size * 1.3), TextAlign::Left, None, window, cx);
}

pub fn draw_line(from: Point<Pixels>, to: Point<Pixels>, w: f32, c: Hsla, window: &mut Window) {
    let mut p = PathBuilder::stroke(px(w));
    p.move_to(from);
    p.line_to(to);
    if let Ok(p) = p.build() {
        window.paint_path(p, c);
    }
}

impl ChartView {
    pub fn new(id: &'static str) -> Self {
        Self {
            chart: Rc::default(),
            id,
            bounds: Rc::default(),
            pointer: None,
        }
    }

    pub fn set(&mut self, chart: Chart, cx: &mut Context<Self>) {
        self.chart = Rc::new(chart);
        cx.notify();
    }

    pub fn chart(&self) -> &Chart {
        &self.chart
    }
}

impl Render for ChartView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let theme = cx.theme();
        if self.chart.series.iter().all(|s| s.points.is_empty()) {
            return div()
                .size_full()
                .flex()
                .items_center()
                .justify_center()
                .text_sm()
                .text_color(theme.muted_foreground)
                .child("Nothing to plot yet")
                .into_any_element();
        }
        let (text, grid, axis) = (theme.muted_foreground, theme.border, theme.foreground);
        let (chart, pointer) = (self.chart.clone(), self.pointer);
        let bounds = self.bounds.clone();
        let paint = move |b: Bounds<Pixels>, _: (), window: &mut Window, cx: &mut App| {
            bounds.set(b);
            let (w, h) = (b.size.width.into(), b.size.height.into());
            let plot = chart.layout(w, h);
            let at = |x: f32, y: f32| b.origin + point(px(x), px(y));
            let [x0, y0, x1, y1] = plot.area;
            for t in &plot.y_ticks {
                draw_line(at(x0, t.at), at(x1, t.at), 1., grid, window);
                let p = at(x0 - 6., t.at - 7.);
                write(t.label.clone(), p, 11., text, TextAlign::Right, window, cx);
            }
            for t in &plot.x_ticks {
                draw_line(at(t.at, y1), at(t.at, y1 + 4.), 1., axis, window);
                let p = at(t.at, y1 + 6.);
                write(t.label.clone(), p, 11., text, TextAlign::Center, window, cx);
            }
            draw_line(at(x0, y0), at(x0, y1), 1., axis, window);
            draw_line(at(x0, y1), at(x1, y1), 1., axis, window);
            for (series, line) in &plot.lines {
                let colour = hue(chart::colour(*series));
                if line.len() > 1 {
                    let mut p = PathBuilder::stroke(px(1.75));
                    p.move_to(at(line[0][0], line[0][1]));
                    line[1..].iter().for_each(|q| p.line_to(at(q[0], q[1])));
                    if let Ok(p) = p.build() {
                        window.paint_path(p, colour);
                    }
                }
                if chart.dots || line.len() == 1 {
                    for q in line {
                        let r = Bounds::centered_at(at(q[0], q[1]), size(px(5.), px(5.)));
                        window.paint_quad(fill(r, colour).corner_radii(px(2.5)));
                    }
                }
            }
            let p = at(0.5 * (x0 + x1), h - 15.);
            write(
                chart.x_label.clone(),
                p,
                11.,
                text,
                TextAlign::Center,
                window,
                cx,
            );
            if let Some(x) = pointer.filter(|x| (x0..=x1).contains(x)) {
                draw_line(at(x, y0), at(x, y1), 1., text, window);
                for (i, v) in chart.nearest(&plot, x) {
                    let q = at(plot.x(v[0]), plot.y(v[1]));
                    let r = Bounds::centered_at(q, size(px(7.), px(7.)));
                    window.paint_quad(fill(r, hue(chart::colour(i))).corner_radii(px(3.5)));
                }
            }
        };
        // the legend also shows the values at the pointer
        let b = self.bounds.get();
        let plot = self.chart.layout(b.size.width.into(), b.size.height.into());
        let near = (self.pointer).map_or(Vec::new(), |x| self.chart.nearest(&plot, x));
        let legend = self.chart.series.iter().enumerate().map(|(i, s)| {
            let value = near
                .iter()
                .find(|n| n.0 == i)
                .map(|n| format!("  {} at {}", chart::label(n.1[1]), chart::label(n.1[0])));
            div()
                .flex()
                .items_center()
                .gap_1()
                .child(div().w(px(12.)).h(px(3.)).bg(hue(chart::colour(i))))
                .child(format!("{}{}", s.name, value.unwrap_or_default()))
        });
        div()
            .size_full()
            .flex()
            .flex_col()
            .text_xs()
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap_x_4()
                    .px_3()
                    .pt_2()
                    .child(self.chart.title.clone())
                    .children(legend),
            )
            .child(
                div()
                    .id(self.id)
                    .flex_1()
                    .min_h_0()
                    .child(canvas(|_, _, _| (), paint).size_full())
                    .on_mouse_move(cx.listener(|this, e: &MouseMoveEvent, _, cx| {
                        this.pointer = Some((e.position.x - this.bounds.get().origin.x).into());
                        cx.notify();
                    }))
                    .on_hover(cx.listener(|this, on: &bool, _, cx| {
                        if !on {
                            this.pointer = None;
                            cx.notify();
                        }
                    })),
            )
            .into_any_element()
    }
}
