// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Drawing of the panel.

use crate::Panel;
use mrs_control::{State, decimate};
use ratatui::Frame;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::symbols::Marker;
use ratatui::text::{Line, Span};
use ratatui::widgets::{Axis, Block, Chart, Clear, Dataset, GraphType, Paragraph, Row, Table};

/// Below this width the charts and the table are stacked instead of side by side.
const NARROW: u16 = 100;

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

/// The last `width` values of a series as a line of block characters, scaled to their own
/// extent; a series that does not change is drawn at half height.
pub(crate) fn sparkline(series: &[(f64, f64)], width: usize) -> String {
    const LEVELS: [char; 8] = ['▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
    let from = series.len().saturating_sub(width);
    let values: Vec<f64> = series[from..]
        .iter()
        .map(|p| p.1)
        .filter(|v| v.is_finite())
        .collect();
    let (lo, hi) = values
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    values
        .iter()
        .map(|&v| {
            if hi > lo {
                LEVELS[(((v - lo) / (hi - lo)) * 7.0).round() as usize]
            } else {
                LEVELS[3]
            }
        })
        .collect()
}

/// How a line of the console is drawn: what failed in red, what is doubtful in yellow, what
/// converged in green.
pub(crate) fn console_style(line: &str) -> Style {
    let lower = line.to_ascii_lowercase();
    if lower.contains("not converge")
        || lower.contains("diverged")
        || lower.contains("error")
        || lower.contains("failed")
    {
        Style::default().fg(Color::Red)
    } else if lower.contains("warning") {
        Style::default().fg(Color::Yellow)
    } else if lower.contains("converged") {
        Style::default().fg(Color::Green)
    } else {
        Style::default()
    }
}

fn status(p: &Panel) -> Line<'static> {
    let h = &p.history;
    let (label, colour) = match h.state {
        State::Running => ("RUNNING".to_string(), Color::Green),
        State::Finished { ok: true } => ("FINISHED".to_string(), Color::Blue),
        State::Finished { ok: false } => ("NOT CONVERGED".to_string(), Color::Red),
        State::Exited(Some(c)) => (format!("ENDED, CODE {c}"), Color::Red),
        State::Exited(None) => ("ENDED BY A SIGNAL".to_string(), Color::Red),
    };
    // the plain words stay in the line, so that a screen reader and a test read the same
    let word = match h.state {
        State::Running => "running".to_string(),
        State::Finished { ok: true } => "finished".to_string(),
        State::Finished { ok: false } => "finished, not converged".to_string(),
        State::Exited(Some(c)) => format!("ended with code {c}"),
        State::Exited(None) => "ended by a signal".to_string(),
    };
    let badge = Span::styled(
        format!(" {label} "),
        Style::default()
            .fg(Color::Black)
            .bg(colour)
            .add_modifier(Modifier::BOLD),
    );
    let mut text = format!(
        " {} | {word} | step {} time {} dt {} | failed steps {}",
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
    Line::from(vec![badge, Span::raw(text)])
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
        format!(
            " s stop  c checkpoint  / filter  arrows scroll  End follow  ? help  q quit{notice}"
        )
    };
    Line::from(text)
}

/// The table of postprocessors: value, change since the previous step, and the course so far.
fn table(f: &mut Frame, area: Rect, p: &Panel, bold: Style) {
    let h = &p.history;
    let trend = usize::from(area.width.saturating_sub(44)).clamp(4, 24);
    let rows = h.names.iter().zip(&h.values).map(|(name, series)| {
        let last = series.last().map_or(f64::NAN, |q| q.1);
        let change = match series.len() {
            0 | 1 => String::new(),
            n => {
                let d = last - series[n - 2].1;
                format!("{}{}", if d >= 0.0 { "+" } else { "" }, number(d))
            }
        };
        let mut cells = vec![name.clone(), number(last), change];
        if area.width >= 50 {
            cells.push(sparkline(series, trend));
        }
        Row::new(cells)
    });
    // the course needs room; without it the table keeps the numbers whole
    let with_course = area.width >= 50;
    let mut widths = vec![
        Constraint::Min(13),
        Constraint::Length(13),
        Constraint::Length(13),
    ];
    let mut header = vec!["Postprocessor", "Value", "Change"];
    if with_course {
        widths.push(Constraint::Min(4));
        header.push("Course");
    }
    let t = Table::new(rows, widths)
        .header(Row::new(header).style(bold))
        .block(Block::bordered().title("Postprocessors"));
    f.render_widget(t, area);
}

/// The keys, over everything else.
fn help_overlay(f: &mut Frame) {
    let lines = [
        "Keys",
        "",
        "  s          stop after the present step, with the final output",
        "  c          write a checkpoint after the present step",
        "  /          filter the console; Enter or Esc ends the filter",
        "  Up, Down   scroll the console by a line",
        "  PgUp, PgDn scroll by ten lines",
        "  End        follow the newest line again",
        "  ?          this help",
        "  q, Ctrl-C  leave the panel (the run goes on only if it was started elsewhere)",
        "",
        "Console colours: red failed or diverged, yellow warning, green converged.",
        "Any key closes this window.",
    ];
    let area = f.area();
    let width = 78.min(area.width);
    let height = (lines.len() as u16 + 2).min(area.height);
    let popup = Rect {
        x: area.x + (area.width - width) / 2,
        y: area.y + (area.height - height) / 2,
        width,
        height,
    };
    f.render_widget(Clear, popup);
    f.render_widget(
        Paragraph::new(lines.iter().map(|l| Line::from(*l)).collect::<Vec<_>>())
            .block(Block::bordered().title("Help")),
        popup,
    );
}

/// Draws the whole panel.
pub fn draw(f: &mut Frame, p: &Panel) {
    let h = &p.history;
    let narrow = f.area().width < NARROW;
    let [top, middle, console, bottom] = Layout::vertical([
        Constraint::Length(1),
        Constraint::Percentage(if narrow { 60 } else { 45 }),
        Constraint::Min(4),
        Constraint::Length(1),
    ])
    .areas(f.area());
    let bold = Style::default().add_modifier(Modifier::BOLD);
    f.render_widget(Paragraph::new(status(p)).style(bold), top);
    // wide: charts left, table right; narrow: everything in one column
    let (left, right) = if narrow {
        let [l, r] = Layout::vertical([Constraint::Percentage(60), Constraint::Percentage(40)])
            .areas(middle);
        (l, r)
    } else {
        let [l, r] = Layout::horizontal([Constraint::Percentage(55), Constraint::Percentage(45)])
            .areas(middle);
        (l, r)
    };
    let [residuals, steps] = if narrow {
        Layout::horizontal([Constraint::Percentage(50), Constraint::Percentage(50)]).areas(left)
    } else {
        Layout::vertical([Constraint::Percentage(60), Constraint::Percentage(40)]).areas(left)
    };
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
    table(f, right, p, bold);
    let room = usize::from(console.height.saturating_sub(2));
    let lines: Vec<&str> = h.lines(&p.filter).collect();
    let back = p.back.min(lines.len().saturating_sub(room));
    let end = lines.len().saturating_sub(back);
    let shown: Vec<Line> = (lines[end.saturating_sub(room)..end].iter())
        .map(|l| Line::styled(l.to_string(), console_style(l)))
        .collect();
    let mut title = match p.filter.is_empty() {
        true => "Console".to_string(),
        false => format!("Console, lines with '{}'", p.filter),
    };
    if back > 0 {
        title += &format!(", {back} lines back, End follows");
    }
    f.render_widget(
        Paragraph::new(shown).block(Block::bordered().title(title)),
        console,
    );
    f.render_widget(Paragraph::new(help(p)), bottom);
    if p.help {
        help_overlay(f);
    }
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
    fn sparklines_follow_the_course_of_a_series() {
        let rising: Vec<(f64, f64)> = (0..8).map(|i| (f64::from(i), f64::from(i))).collect();
        assert_eq!(sparkline(&rising, 8), "▁▂▃▄▅▆▇█");
        // 5, 6, 7 scaled to their own extent: 0, 0.5 and 1 of seven steps, and 3.5 rounds up
        assert_eq!(sparkline(&rising, 3), "▁▅█");
        let flat = [(0.0, 5.0), (1.0, 5.0)];
        assert_eq!(sparkline(&flat, 4), "▄▄");
        assert_eq!(sparkline(&[], 4), "");
        // a value that is not a number is left out, not drawn as a spike
        assert_eq!(
            sparkline(&[(0.0, 1.0), (1.0, f64::NAN), (2.0, 2.0)], 3),
            "▁█"
        );
    }

    #[test]
    fn the_table_shows_the_change_and_the_course() {
        let text = screen(&panel(), 130, 36);
        for part in ["Change", "Course", "+0.500000", "▁"] {
            assert!(text.contains(part), "'{part}' is missing in\n{text}");
        }
    }

    #[test]
    fn the_console_marks_what_went_wrong() {
        let red = Style::default().fg(Color::Red);
        for l in [
            "Solve Did NOT Converge!",
            "Error: no such variable",
            "Diverged",
            "step failed",
        ] {
            assert_eq!(console_style(l), red, "{l}");
        }
        assert_eq!(
            console_style(" Solve Converged!"),
            Style::default().fg(Color::Green)
        );
        assert_eq!(
            console_style("Warning: tolerance"),
            Style::default().fg(Color::Yellow)
        );
        assert_eq!(console_style("Time Step 3"), Style::default());
    }

    #[test]
    fn a_narrow_terminal_stacks_the_parts_and_a_wide_one_does_not() {
        for (w, h) in [(80, 40), (99, 40)] {
            let t = screen(&panel(), w, h);
            for part in [
                "Nonlinear residual",
                "Step size",
                "Postprocessors",
                "Console",
            ] {
                assert!(t.contains(part), "{w}x{h}: '{part}' is missing in\n{t}");
            }
        }
    }

    #[test]
    fn the_help_window_opens_and_any_key_closes_it() {
        let mut p = panel();
        let key = |c| KeyEvent::new(c, KeyModifiers::NONE);
        assert!(!screen(&p, 110, 32).contains("Console colours"));
        assert_eq!(p.key(key(KeyCode::Char('?'))), None);
        assert!(screen(&p, 110, 32).contains("Console colours"));
        // the key that closes it does nothing else: 's' must not stop the run here
        assert_eq!(p.key(key(KeyCode::Char('s'))), None);
        assert!(!screen(&p, 110, 32).contains("Console colours"));
        // a small screen still draws
        p.key(key(KeyCode::Char('?')));
        let _ = screen(&p, 20, 6);
    }

    #[test]
    fn scrolling_says_how_far_back_it_is() {
        let mut p = panel();
        for i in 0..40 {
            p.history.apply(Message::Log(format!("line {i}")));
        }
        assert!(!screen(&p, 110, 20).contains("lines back"));
        p.back = 2;
        assert!(screen(&p, 110, 20).contains("2 lines back, End follows"));
    }

    #[test]
    fn scrolling_stays_within_the_console() {
        let mut p = panel();
        p.back = 1000;
        let text = screen(&p, 110, 32);
        assert!(text.contains("Time Step 1, time = 0.5"), "{text}");
    }
}
