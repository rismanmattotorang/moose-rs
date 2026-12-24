// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Drawing of the panel.

use crate::Panel;
use mrs_control::{State, decimate};
use ratatui::Frame;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::symbols::Marker;
use ratatui::text::Line;
use ratatui::widgets::{Axis, Block, Chart, Dataset, GraphType, Paragraph, Row, Table};

/// A number in the way of the solver's console.
fn number(x: f64) -> String {
    if x == 0.0 || (1e-3..1e5).contains(&x.abs()) {
        format!("{x:.6}")
    } else {
        format!("{x:.6e}")
    }
}

/// Lowest and highest value, widened if they are equal.
fn extent(values: impl Iterator<Item = f64>) -> [f64; 2] {
    let (lo, hi) = values
        .filter(|v| v.is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
            (lo.min(v), hi.max(v))
        });
    match (lo.is_finite(), hi > lo) {
        (false, _) => [0.0, 1.0],
        (true, true) => [lo, hi],
        (true, false) => [lo - 0.5, hi + 0.5],
    }
}

/// A line chart of one series, reduced to the width of its area.
fn chart(f: &mut Frame, area: Rect, title: &str, series: &[(f64, f64)], x: &str, y: &str) {
    let small = decimate(series, usize::from(area.width.max(1)));
    let (xs, ys) = (
        extent(small.iter().map(|p| p.0)),
        extent(small.iter().map(|p| p.1)),
    );
    let labels = |b: [f64; 2]| vec![Line::from(number(b[0])), Line::from(number(b[1]))];
    let data = Dataset::default()
        .marker(Marker::Braille)
        .graph_type(GraphType::Line)
        .style(Style::default().fg(Color::Cyan))
        .data(&small);
    let c = Chart::new(vec![data])
        .block(Block::bordered().title(title.to_string()))
        .x_axis(
            Axis::default()
                .title(x.to_string())
                .bounds(xs)
                .labels(labels(xs)),
        )
        .y_axis(
            Axis::default()
                .title(y.to_string())
                .bounds(ys)
                .labels(labels(ys)),
        );
    f.render_widget(c, area);
}

fn status(p: &Panel) -> Line<'static> {
    let h = &p.history;
    let state = match h.state {
        State::Running => "running".to_string(),
        State::Finished { ok: true } => "finished".to_string(),
        State::Finished { ok: false } => "finished, not converged".to_string(),
        State::Exited(Some(c)) => format!("ended with code {c}"),
        State::Exited(None) => "ended by a signal".to_string(),
    };
    let mut text = format!(
        " {} | {state} | step {} time {} dt {} | failed steps {}",
        p.title,
        h.step,
        number(h.time),
        number(h.dt),
        h.failures
    );
    if let Some(q) = h.contraction {
        text += &format!(" | contraction factor {q:.3e}");
    }
    if h.refused > 0 {
        text += &format!(" | {} records refused", h.refused);
    }
    Line::from(text)
}

fn help(p: &Panel) -> Line<'static> {
    let text = if p.typing {
        format!(" filter: {}_   (Enter to end)", p.filter)
    } else {
        let notice = if p.notice.is_empty() {
            String::new()
        } else {
            format!("   [{}]", p.notice)
        };
        format!(" s stop  c checkpoint  / filter  arrows scroll  q quit{notice}")
    };
    Line::from(text)
}

/// Draws the whole panel.
pub fn draw(f: &mut Frame, p: &Panel) {
    let h = &p.history;
    let [top, middle, console, bottom] = Layout::vertical([
        Constraint::Length(1),
        Constraint::Percentage(45),
        Constraint::Min(4),
        Constraint::Length(1),
    ])
    .areas(f.area());
    let bold = Style::default().add_modifier(Modifier::BOLD);
    f.render_widget(Paragraph::new(status(p)).style(bold), top);
    let [left, right] =
        Layout::horizontal([Constraint::Percentage(60), Constraint::Percentage(40)]).areas(middle);
    let [residuals, steps] =
        Layout::vertical([Constraint::Percentage(60), Constraint::Percentage(40)]).areas(left);
    // a residual of zero has no logarithm: it is drawn at the smallest positive number
    let log: Vec<(f64, f64)> = (h.nonlinear.iter())
        .map(|&(k, r)| (k, r.max(f64::MIN_POSITIVE).log10()))
        .collect();
    chart(
        f,
        residuals,
        "Nonlinear residual",
        &log,
        "iteration",
        "log10 |R|",
    );
    chart(f, steps, "Step size", &h.steps, "time", "dt");
    let rows = h
        .latest()
        .map(|(n, v)| Row::new(vec![n.to_string(), number(v)]));
    let table = Table::new(
        rows,
        [Constraint::Percentage(55), Constraint::Percentage(45)],
    )
    .header(Row::new(vec!["Postprocessor", "Value"]).style(bold))
    .block(Block::bordered().title("Postprocessors"));
    f.render_widget(table, right);
    let room = usize::from(console.height.saturating_sub(2));
    let lines: Vec<&str> = h.lines(&p.filter).collect();
    let end = lines
        .len()
        .saturating_sub(p.back.min(lines.len().saturating_sub(room)));
    let shown: Vec<Line> = (lines[end.saturating_sub(room)..end].iter())
        .map(|l| Line::from(l.to_string()))
        .collect();
    let title = match p.filter.is_empty() {
        true => "Console".to_string(),
        false => format!("Console, lines with '{}'", p.filter),
    };
    f.render_widget(
        Paragraph::new(shown).block(Block::bordered().title(title)),
        console,
    );
    f.render_widget(Paragraph::new(help(p)), bottom);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Action;
    use mrs_control::{Command, Message};
    use mrs_exec::Event;
    use ratatui::Terminal;
    use ratatui::backend::TestBackend;
    use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};

    fn screen(p: &Panel, width: u16, height: u16) -> String {
        let mut t = Terminal::new(TestBackend::new(width, height)).expect("a terminal");
        t.draw(|f| draw(f, p)).expect("drawn");
        let b = t.backend().buffer();
        let mut out = String::new();
        for y in 0..height {
            for x in 0..width {
                out += b[(x, y)].symbol();
            }
            out.push('\n');
        }
        out
    }

    fn panel() -> Panel {
        let mut p = Panel {
            title: "heat.i".into(),
            ..Panel::default()
        };
        for step in 1..=3usize {
            let time = step as f64 * 0.5;
            let mut all = vec![Event::Step {
                step,
                time,
                dt: 0.5,
            }];
            for iteration in 0..4 {
                let norm = 10f64.powi(-3 * iteration as i32);
                all.push(Event::Nonlinear { iteration, norm });
            }
            all.push(Event::Solved { converged: true });
            all.push(Event::Values {
                time,
                names: vec!["average_T".into(), "flux".into()],
                values: vec![300.0 + time, -1.25e-7],
            });
            for e in all {
                p.history.apply(Message::Event(e));
            }
            p.history
                .apply(Message::Log(format!("Time Step {step}, time = {time}")));
            p.history.apply(Message::Log(" Solve Converged!".into()));
        }
        p
    }

    #[test]
    fn the_panel_shows_the_run() {
        let text = screen(&panel(), 110, 32);
        for part in [
            "heat.i | running | step 3 time 1.500000 dt 0.500000",
            "Nonlinear residual",
            "Step size",
            "average_T",
            "301.500000",
            "-1.250000e-7",
            "Time Step 3, time = 1.5",
            "s stop  c checkpoint",
        ] {
            assert!(text.contains(part), "'{part}' is missing in\n{text}");
        }
        // the curve is drawn
        assert!(
            text.chars().any(|c| ('\u{2801}'..='\u{28ff}').contains(&c)),
            "{text}"
        );
    }

    #[test]
    fn it_fits_a_small_terminal_and_an_empty_run() {
        let empty = Panel::default();
        for (w, h) in [(20, 8), (80, 24), (1, 1)] {
            let _ = screen(&empty, w, h);
            let _ = screen(&panel(), w, h);
        }
    }

    #[test]
    fn the_filter_selects_lines() {
        let mut p = panel();
        let key = |c| KeyEvent::new(c, KeyModifiers::NONE);
        assert_eq!(p.key(key(KeyCode::Char('/'))), None);
        for c in "Converged".chars() {
            assert_eq!(p.key(key(KeyCode::Char(c))), None);
        }
        assert!(screen(&p, 110, 32).contains("filter: Converged_"));
        p.key(key(KeyCode::Enter));
        let text = screen(&p, 110, 32);
        assert!(
            text.contains("Console, lines with 'Converged'") && text.contains("Solve Converged!")
        );
        assert!(!text.contains("Time Step 3, time"), "{text}");
    }

    #[test]
    fn keys_send_commands_while_the_run_lasts() {
        let mut p = panel();
        let key = |c| KeyEvent::new(c, KeyModifiers::NONE);
        assert_eq!(
            p.key(key(KeyCode::Char('s'))),
            Some(Action::Send(Command::Stop))
        );
        assert_eq!(
            p.key(key(KeyCode::Char('c'))),
            Some(Action::Send(Command::Checkpoint))
        );
        assert_eq!(p.key(key(KeyCode::Char('q'))), Some(Action::Quit));
        p.history
            .apply(Message::Event(Event::Finished { ok: true }));
        assert_eq!(p.key(key(KeyCode::Char('s'))), None);
        assert!(screen(&p, 110, 32).contains("| finished |"));
        let stop = KeyEvent::new(KeyCode::Char('c'), KeyModifiers::CONTROL);
        assert_eq!(p.key(stop), Some(Action::Quit));
    }

    #[test]
    fn scrolling_stays_within_the_console() {
        let mut p = panel();
        p.back = 1000;
        let text = screen(&p, 110, 32);
        assert!(text.contains("Time Step 1, time = 0.5"), "{text}");
    }
}
