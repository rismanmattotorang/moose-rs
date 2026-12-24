// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! State of the workbench and what its commands do. How it looks is in `panels`.

use crate::backend::{Backend, Reply};
use crate::plot::ChartView;
use crate::stage::{Stage, StageEvent};
use gpui_kit::component::input::{
    EditorState, InputEvent, InputState, TextDecoration, TextDecorationCollection,
};
use gpui_kit::component::notification::Notification;
use gpui_kit::component::{ActiveTheme as _, Theme, ThemeMode, WindowExt as _};
use gpui_kit::*;
use mrs_gui_core::chart::{Chart, Series, Table, label};
use mrs_gui_core::check::{self, Finding, Level};
use mrs_gui_core::compare::{Difference, compare};
use mrs_gui_core::document::{Document, leaf, parent};
use mrs_gui_core::form::{Form, file_of};
use mrs_gui_core::protocol::*;
use mrs_gui_core::study::{Study, Sweep, values};
use mrs_gui_core::syntax::{Param, Syntax};
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;
use std::time::Duration;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Left {
    Model,
    Files,
    Runs,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Middle {
    Settings,
    Text,
    Form,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Main {
    Graphics,
    Curves,
    Study,
    Versions,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bottom {
    Messages,
    Log,
    Convergence,
}

/// A parameter in the settings.
pub struct Row {
    pub path: String,
    /// None for one that the syntax does not know.
    pub param: Option<Param>,
    pub input: Entity<InputState>,
    /// What is wrong with the text as it stands.
    pub error: Option<String>,
    _events: Subscription,
}

pub struct SweepRow {
    pub path: String,
    pub input: Entity<InputState>,
    _events: Subscription,
}

/// A choice in the overlay.
#[derive(Clone)]
pub struct Pick {
    pub title: String,
    pub detail: String,
    /// A remark at the right side: a key, or that something is missing.
    pub note: String,
    pub act: Act,
}
#[derive(Clone)]
pub enum Act {
    Command(fn(&mut Workbench, &mut Window, &mut Context<Workbench>)),
    Select(String),
    /// Block to add to, and the type.
    Add(String, Option<String>),
    /// A block with a name of its own.
    AddFixed(String, String),
    OpenFile(String),
    Discard(Box<Act>),
    SaveFirst(Box<Act>),
    SetType(String, String),
    Sweep(String),
    CompareRuns(String, String),
    Close,
}

/// What the overlay is for.
#[derive(Clone, PartialEq)]
pub enum Purpose {
    Commands,
    Add(String),
    SetType(String),
    Sweep,
    Unsaved,
    CompareRuns,
    /// Asks for a name; the text is the block.
    Rename(String),
    SaveAs,
    NewFile,
    Note,
}
impl Purpose {
    pub fn is_prompt(&self) -> bool {
        matches!(
            self,
            Self::Rename(_) | Self::SaveAs | Self::NewFile | Self::Note
        )
    }
    pub fn title(&self) -> String {
        match self {
            Self::Commands => "Commands, blocks and objects".into(),
            Self::Add(b) if b.is_empty() => "Add a block".into(),
            Self::Add(b) => format!("Add to {b}"),
            Self::SetType(b) => format!("Type of {b}"),
            Self::Sweep => "Parameter to vary".into(),
            Self::Unsaved => "The input has changes that are not saved".into(),
            Self::CompareRuns => "Compare the results of two runs".into(),
            Self::Rename(b) => format!("New name of {b}"),
            Self::SaveAs => "Save as".into(),
            Self::NewFile => "Name of the new input".into(),
            Self::Note => "What is special about this version?".into(),
        }
    }
}

pub struct Overlay {
    pub purpose: Purpose,
    pub input: Entity<InputState>,
    pub picks: Vec<Pick>,
    pub selected: usize,
    pub error: Option<String>,
    pub list: UniformListScrollHandle,
    pending: Option<Act>,
    _events: Subscription,
}

pub struct Workbench {
    pub backend: Rc<dyn Backend>,
    pub focus: FocusHandle,
    pub hello: Hello,
    pub syntax: Rc<Syntax>,

    pub file: Option<String>,
    pub doc: Document,
    pub findings: Vec<Finding>,
    /// Outcome of the check by the solver.
    pub verdict: Option<Checked>,
    pub selected: String,
    pub closed: BTreeSet<String>,
    pub rows: Vec<Row>,
    pub show_all: bool,
    pub tree_filter: Entity<InputState>,
    pub param_filter: Entity<InputState>,
    pub editor: Entity<EditorState>,
    colours: TextDecorationCollection,
    pub form: Form,

    pub left: Left,
    pub middle: Middle,
    pub main: Main,
    pub bottom: Bottom,
    /// Only the simplified form and the results are shown.
    pub app_mode: bool,
    pub overlay: Option<Overlay>,

    pub folder: String,
    pub entries: Vec<Entry>,
    pub runs: Vec<Run>,
    /// The run whose log is shown, and its lines.
    pub run: Option<RunId>,
    pub log: Vec<SharedString>,
    pub log_scroll: UniformListScrollHandle,
    next_line: usize,
    pub options: RunOptions,
    pub busy: Option<&'static str>,

    pub stage: Entity<Stage>,
    pub curves: Entity<ChartView>,
    pub convergence: Entity<ChartView>,
    pub study_chart: Entity<ChartView>,
    pub tables: BTreeMap<String, Table>,
    /// Curves shown: file and column.
    pub plotted: BTreeSet<(String, String)>,
    pub x_axis: Option<String>,
    pub log_y: bool,
    pub history: Option<Series>,
    /// Values along a line in the graphics; shown instead of the curves over time.
    pub line: Option<Series>,

    pub sweeps: Vec<SweepRow>,
    pub together: bool,
    pub studies: Vec<StudyState>,
    pub study_x: Option<String>,

    pub versions: Vec<Version>,
    /// The version compared with the present text.
    pub compared: Option<(usize, String, Vec<Difference>)>,
    pub run_difference: Option<(String, Vec<(String, f64)>)>,
    _events: Vec<Subscription>,
}

actions!(
    workbench,
    [
        Palette,
        Save,
        SaveAs,
        NewInput,
        Undo,
        Redo,
        Check,
        MakeMesh,
        Solve,
        Stop,
        AddBlock,
        Remove,
        Duplicate,
        Rename,
        ToggleActive,
        ToggleTheme,
        ToggleApp,
        ShowText,
        ShowSettings,
        KeepVersion,
        Close,
        Quit
    ]
);

/// Keys, the same on all systems but for the name of the main one.
pub fn bind_keys(cx: &mut App) {
    // `secondary` is the main key of the system: ⌘ or Ctrl
    let keys: [(&str, Box<dyn Action>); 20] = [
        ("secondary-k", Box::new(Palette)),
        ("secondary-shift-p", Box::new(Palette)),
        ("secondary-s", Box::new(Save)),
        ("secondary-shift-s", Box::new(SaveAs)),
        ("secondary-n", Box::new(NewInput)),
        ("secondary-z", Box::new(Undo)),
        ("secondary-shift-z", Box::new(Redo)),
        ("secondary-b", Box::new(Check)),
        ("secondary-m", Box::new(MakeMesh)),
        ("secondary-enter", Box::new(Solve)),
        ("secondary-.", Box::new(Stop)),
        ("secondary-shift-a", Box::new(AddBlock)),
        ("secondary-d", Box::new(Duplicate)),
        ("f2", Box::new(Rename)),
        ("secondary-backspace", Box::new(Remove)),
        ("secondary-/", Box::new(ToggleActive)),
        ("secondary-1", Box::new(ShowSettings)),
        ("secondary-2", Box::new(ShowText)),
        ("escape", Box::new(Close)),
        ("secondary-q", Box::new(Quit)),
    ];
    let place = KeyBindingContextPredicate::parse("Workbench")
        .ok()
        .map(Rc::new);
    let all: Vec<KeyBinding> = (keys.into_iter())
        .filter_map(|(k, a)| KeyBinding::load(k, a, place.clone(), false, None, cx).ok())
        .collect();
    cx.bind_keys(all);
}

/// Commands of the palette: name, what it does, key.
pub const COMMANDS: &[(
    &str,
    &str,
    &str,
    fn(&mut Workbench, &mut Window, &mut Context<Workbench>),
)] = &[
    ("Run", "Save and solve", "⌘↩", |w, win, cx| {
        w.solve(win, cx)
    }),
    ("Stop", "Stop the run", "⌘.", |w, win, cx| w.stop(win, cx)),
    (
        "Check",
        "Let the solver build the problem without solving",
        "⌘B",
        |w, win, cx| w.check(win, cx),
    ),
    ("Mesh", "Make the mesh and show it", "⌘M", |w, win, cx| {
        w.mesh(win, cx)
    }),
    ("Save", "Write the input", "⌘S", |w, win, cx| {
        w.save(win, cx)
    }),
    (
        "Save as…",
        "Write the input under another name",
        "⇧⌘S",
        |w, win, cx| w.ask_for(Purpose::SaveAs, win, cx),
    ),
    (
        "New input",
        "Start from a small working example",
        "⌘N",
        |w, win, cx| w.ask_for(Purpose::NewFile, win, cx),
    ),
    (
        "Open folder…",
        "Work in another folder",
        "",
        |w, win, cx| w.open_folder(win, cx),
    ),
    (
        "Add a block",
        "To the selected block",
        "⇧⌘A",
        |w, win, cx| w.add(win, cx),
    ),
    (
        "Add a top-level block",
        "Such as Materials or Functions",
        "",
        |w, win, cx| w.ask_for(Purpose::Add(String::new()), win, cx),
    ),
    (
        "Duplicate block",
        "A copy of the selected block",
        "⌘D",
        |w, win, cx| w.duplicate(win, cx),
    ),
    (
        "Rename block",
        "With all references to it",
        "F2",
        |w, win, cx| w.rename(win, cx),
    ),
    (
        "Remove block",
        "Delete the selected block",
        "⌘⌫",
        |w, win, cx| w.remove(win, cx),
    ),
    (
        "Switch block on or off",
        "Through active and inactive",
        "⌘/",
        |w, win, cx| w.toggle_active(win, cx),
    ),
    ("Undo", "", "⌘Z", |w, win, cx| w.undo(true, win, cx)),
    ("Redo", "", "⇧⌘Z", |w, win, cx| w.undo(false, win, cx)),
    (
        "Keep a version",
        "Save this state of the input with a note",
        "",
        |w, win, cx| w.ask_for(Purpose::Note, win, cx),
    ),
    (
        "Compare two runs",
        "Largest differences of all variables",
        "",
        |w, win, cx| w.ask_for(Purpose::CompareRuns, win, cx),
    ),
    (
        "Vary a parameter",
        "Add a parameter to the study",
        "",
        |w, win, cx| w.ask_for(Purpose::Sweep, win, cx),
    ),
    ("Export curves as CSV", "", "", |w, _, cx| {
        w.export_curves(true, cx)
    }),
    ("Export curves as SVG", "", "", |w, _, cx| {
        w.export_curves(false, cx)
    }),
    ("Export picture as PNG", "", "", |w, _, cx| {
        w.stage.update(cx, |s, cx| s.export(cx))
    }),
    (
        "App view",
        "Only the form and the results",
        "",
        |w, _, cx| w.toggle_app(cx),
    ),
    ("Light or dark", "", "", |w, win, cx| {
        w.toggle_theme(win, cx)
    }),
];

/// A key as the keyboards of a system name it.
pub fn key_name(key: &str, mac: bool) -> String {
    if mac {
        return key.into();
    }
    let names = [
        ("⇧⌘", "Ctrl+Shift+"),
        ("⌘", "Ctrl+"),
        ("↩", "Enter"),
        ("⌫", "Backspace"),
    ];
    names
        .iter()
        .fold(key.to_string(), |k, (a, b)| k.replace(a, b))
}

/// The input that a new model starts from.
pub const START: &str = "\
# Heat conduction in a square, 1 W/(m K), hot at the left and cold at the right side
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 20
  ny = 20
[]

[Variables]
  [T]
    initial_condition = 300 # K
  []
[]

[Kernels]
  [conduction]
    type = Diffusion
    variable = T
  []
[]

[BCs]
  [hot]
    type = DirichletBC
    variable = T
    boundary = left
    value = 400
  []
  [cold]
    type = DirichletBC
    variable = T
    boundary = right
    value = 300
  []
[]

[Postprocessors]
  [T_mean]
    type = ElementAverageValue
    variable = T
  []
[]

[Executioner]
  type = Steady
  solve_type = NEWTON
[]

[Outputs]
  exodus = true
  csv = true
[]
";

impl Workbench {
    pub fn new(
        backend: Rc<dyn Backend>,
        open: Option<String>,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        let line = |text: &'static str, window: &mut Window, cx: &mut Context<Self>| {
            cx.new(|cx| InputState::new(window, cx).placeholder(text))
        };
        let tree_filter = line("Filter the model", window, cx);
        let param_filter = line("Find a parameter", window, cx);
        let editor = cx.new(|cx| EditorState::new(window, cx).line_number(true));
        let colours = editor.update(cx, |e, cx| e.create_decorations_collection(Vec::new(), cx));
        let stage = cx.new(|cx| Stage::new(backend.clone(), window, cx));
        let events = vec![
            cx.subscribe(&tree_filter, |_, _, _: &InputEvent, cx| cx.notify()),
            cx.subscribe_in(
                &param_filter,
                window,
                |this, _, e: &InputEvent, window, cx| {
                    if matches!(e, InputEvent::Change) {
                        this.make_rows(window, cx);
                    }
                },
            ),
            cx.subscribe_in(
                &editor,
                window,
                |this, editor, e: &InputEvent, window, cx| {
                    if matches!(e, InputEvent::Change) {
                        let text = editor.read(cx).value().to_string();
                        if text != this.doc.text() {
                            this.doc.set_text(text);
                            this.changed(false, window, cx);
                        }
                    }
                },
            ),
            cx.subscribe_in(
                &stage,
                window,
                |this, _, e: &StageEvent, window, cx| match e {
                    StageEvent::History { name, points } => {
                        this.history = Some(Series {
                            name: name.clone(),
                            points: points.clone(),
                        });
                        this.plot(cx);
                    }
                    StageEvent::Line { name, points } => {
                        this.line = Some(Series {
                            name: name.clone(),
                            points: points.clone(),
                        });
                        this.main = Main::Curves;
                        this.plot(cx);
                    }
                    StageEvent::Problem(p) => this.problem(p, window, cx),
                },
            ),
        ];
        let mut this = Self {
            backend,
            focus: cx.focus_handle(),
            hello: Hello::default(),
            syntax: Rc::new(Syntax::built_in()),
            file: None,
            doc: Document::new(""),
            findings: Vec::new(),
            verdict: None,
            selected: String::new(),
            closed: BTreeSet::new(),
            rows: Vec::new(),
            show_all: false,
            tree_filter,
            param_filter,
            editor,
            colours,
            form: Form::default(),
            left: Left::Files,
            middle: Middle::Settings,
            main: Main::Graphics,
            bottom: Bottom::Messages,
            app_mode: false,
            overlay: None,
            folder: String::new(),
            entries: Vec::new(),
            runs: Vec::new(),
            run: None,
            log: Vec::new(),
            log_scroll: UniformListScrollHandle::new(),
            next_line: 0,
            options: RunOptions::default(),
            busy: None,
            stage,
            curves: cx.new(|_| ChartView::new("curves")),
            convergence: cx.new(|_| ChartView::new("convergence")),
            study_chart: cx.new(|_| ChartView::new("study-chart")),
            tables: BTreeMap::new(),
            plotted: BTreeSet::new(),
            x_axis: None,
            log_y: false,
            history: None,
            line: None,
            sweeps: Vec::new(),
            together: false,
            studies: Vec::new(),
            study_x: None,
            versions: Vec::new(),
            compared: None,
            run_difference: None,
            _events: events,
        };
        // the root of the window takes the focus when it is made, after this; and it goes to nobody
        // when a field that has it disappears. The keys would then reach nothing.
        cx.defer_in(window, |this, window, cx| window.focus(&this.focus, cx));
        let lost = cx.on_focus_lost(window, |this, window, cx| window.focus(&this.focus, cx));
        this._events.push(lost);
        // the picture and the colours of the text follow the theme, also when the system changes it
        let theme = cx.observe_global_in::<component::Theme>(window, |this, _, cx| {
            let dark = cx.theme().is_dark();
            this.stage.update(cx, |s, cx| s.set_dark(dark, cx));
            this.colour_text(cx);
        });
        this._events.push(theme);
        this.greet(open, window, cx);
        this
    }

    /// Asks the service and hands over the answer.
    pub fn ask(
        &self,
        ask: Ask,
        window: &mut Window,
        cx: &mut Context<Self>,
        then: impl FnOnce(&mut Self, Reply<Answer>, &mut Window, &mut Context<Self>) + 'static,
    ) {
        let answer = self.backend.ask(ask);
        cx.spawn_in(window, async move |this, cx| {
            let answer = answer.await;
            this.update_in(cx, |this, window, cx| then(this, answer, window, cx))
                .ok();
        })
        .detach();
    }

    pub fn problem(&mut self, text: &str, window: &mut Window, cx: &mut Context<Self>) {
        self.busy = None;
        if !text.is_empty() {
            window.push_notification(Notification::error(text.to_string()), cx);
        }
        cx.notify();
    }

    /// First requests to a service.
    fn greet(&mut self, open: Option<String>, window: &mut Window, cx: &mut Context<Self>) {
        self.ask(Ask::Hello, window, cx, |this, a, window, cx| match a {
            Ok(Answer::Hello(h)) => {
                this.hello = h;
                cx.notify();
            }
            Ok(_) => {}
            Err(e) => this.problem(&e, window, cx),
        });
        self.ask(Ask::Schema, window, cx, |this, a, window, cx| {
            // without a solver the built-in syntax serves alone
            if let Ok(Answer::Text(t)) = a {
                let mut s = Syntax::built_in();
                if s.apply_solver(&t).is_ok() {
                    this.syntax = Rc::new(s);
                    this.changed(false, window, cx);
                }
            }
        });
        self.list(String::new(), window, cx);
        self.refresh_runs(window, cx);
        if let Some(f) = open {
            self.open_file(f, window, cx);
        }
    }

    pub fn open_folder(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(other) = self.backend.clone().other_folder(cx) else {
            self.problem("The server decides which folder is served", window, cx);
            return;
        };
        cx.spawn_in(window, async move |this, cx| {
            let other = other.await;
            this.update_in(cx, |this, window, cx| match other {
                Ok(b) => {
                    this.stage.update(cx, |s, cx| s.set_backend(b.clone(), cx));
                    this.backend = b;
                    this.file = None;
                    this.doc = Document::new("");
                    this.runs.clear();
                    this.run = None;
                    this.log.clear();
                    this.tables.clear();
                    this.plotted.clear();
                    this.versions.clear();
                    this.studies.clear();
                    this.left = Left::Files;
                    this.changed(true, window, cx);
                    this.greet(None, window, cx);
                }
                Err(e) => this.problem(&e, window, cx),
            })
            .ok();
        })
        .detach();
    }

    pub fn list(&mut self, folder: String, window: &mut Window, cx: &mut Context<Self>) {
        let ask = Ask::List {
            folder: folder.clone(),
        };
        self.ask(ask, window, cx, move |this, a, window, cx| match a {
            Ok(Answer::Folder(e)) => {
                (this.folder, this.entries) = (folder, e);
                cx.notify();
            }
            Ok(_) => {}
            Err(e) => this.problem(&e, window, cx),
        });
    }

    // ---- the input ----

    /// Opens a file from the list: an input, a result or a table.
    pub fn open(&mut self, file: String, window: &mut Window, cx: &mut Context<Self>) {
        let kind = file.rsplit('.').next().unwrap_or("");
        match kind {
            "csv" => {
                self.read_table(file, true, window, cx);
                self.main = Main::Curves;
            }
            "i" if self.doc.is_changed() => {
                self.pending(Act::OpenFile(file), window, cx);
            }
            "i" => self.open_file(file, window, cx),
            _ => {
                self.stage.update(cx, |s, cx| s.load(file, window, cx));
                self.main = Main::Graphics;
            }
        }
        cx.notify();
    }

    pub fn open_file(&mut self, file: String, window: &mut Window, cx: &mut Context<Self>) {
        let ask = Ask::Read { file: file.clone() };
        self.ask(ask, window, cx, move |this, a, window, cx| match a {
            Ok(Answer::Text(t)) => this.take_text(file, t, window, cx),
            Ok(_) => {}
            Err(e) => this.problem(&e, window, cx),
        });
    }

    fn take_text(
        &mut self,
        file: String,
        text: String,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        self.doc = Document::new(text);
        self.selected = self
            .doc
            .outline()
            .children("")
            .first()
            .cloned()
            .unwrap_or_default();
        self.closed.clear();
        self.verdict = None;
        self.sweeps.clear();
        self.form = Form::default();
        self.compared = None;
        self.left = Left::Model;
        self.changed(true, window, cx);
        window.set_window_title(&format!("{file} · MOOSE-RS"));
        let form = Ask::Read {
            file: file_of(&file),
        };
        self.ask(form, window, cx, |this, a, _, cx| {
            // most inputs have no form
            if let Ok(Answer::Text(t)) = a {
                this.form = Form::parse(&t).unwrap_or_default();
                cx.notify();
            }
        });
        self.file = Some(file);
        self.refresh_versions(window, cx);
    }

    /// Everything that follows from a changed text.
    pub fn changed(&mut self, to_editor: bool, window: &mut Window, cx: &mut Context<Self>) {
        self.findings = if self.doc.text().trim().is_empty() {
            Vec::new()
        } else {
            check::check(&self.doc, &self.syntax)
        };
        self.verdict = None;
        if to_editor {
            let text = self.doc.text().to_string();
            // placing the cursor takes the focus, also when the text is not shown
            let focused = window.focused(cx);
            self.editor.update(cx, |e, cx| {
                if e.value() != text.as_str() {
                    let (at, scroll) = (e.cursor_position(), e.scroll_offset());
                    e.set_value(text, window, cx);
                    e.set_cursor_position(at, window, cx);
                    e.set_scroll_offset(scroll, cx);
                }
            });
            if let Some(f) = focused {
                window.focus(&f, cx);
            }
        }
        self.colour_text(cx);
        // after a mistake in the text, the settings wait until it can be read again
        if self.doc.error().is_none() {
            while !self.selected.is_empty() && self.doc.outline().section(&self.selected).is_none()
            {
                self.selected = parent(&self.selected).to_string();
            }
            self.make_rows(window, cx);
        }
        cx.notify();
    }

    /// Colours of the text: blocks, names, comments, and lines with findings.
    fn colour_text(&mut self, cx: &mut Context<Self>) {
        let theme = cx.theme();
        let of = |c: Hsla| HighlightStyle {
            color: Some(c),
            ..HighlightStyle::default()
        };
        let (block, name, note) = (
            of(theme.primary),
            of(theme.info),
            of(theme.muted_foreground),
        );
        let text = self.doc.text();
        let mut all: Vec<TextDecoration> = Vec::new();
        let o = self.doc.outline();
        for s in &o.sections {
            all.push(TextDecoration::new(s.header.clone(), block));
        }
        for f in &o.fields {
            let whole = &text[f.span.start..f.value.start];
            let n = whole.find('=').unwrap_or(whole.len());
            let end = f.span.start + whole[..n].trim_end().len();
            all.push(TextDecoration::new(f.span.start..end, name));
        }
        let mut at = 0;
        for l in text.split_inclusive('\n') {
            // a `#` inside of quotes is not a comment
            let mut quote = None;
            for (i, c) in l.char_indices() {
                match (c, quote) {
                    ('\'' | '"', None) => quote = Some(c),
                    (c, Some(q)) if c == q => quote = None,
                    ('#', None) => {
                        let end = at + l.trim_end().len();
                        all.push(TextDecoration::new(at + i..end, note));
                        break;
                    }
                    _ => {}
                }
            }
            at += l.len();
        }
        all.retain(|d| !d.range.is_empty());
        self.colours.set(all, cx);
    }

    pub fn select(&mut self, path: String, window: &mut Window, cx: &mut Context<Self>) {
        if self.selected != path {
            self.selected = path;
            self.param_filter
                .update(cx, |f, cx| f.set_value("", window, cx));
            self.make_rows(window, cx);
        }
        if self.middle == Middle::Text {
            self.show_line(window, cx);
        } else if self.middle == Middle::Form {
            self.middle = Middle::Settings;
        }
        self.left = Left::Model;
        cx.notify();
    }

    /// Moves the text to the selected block.
    pub fn show_line(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if let Some(line) = self.doc.outline().section(&self.selected).map(|s| s.line) {
            self.go_to_line(line, window, cx);
        }
    }

    fn go_to_line(&mut self, line: usize, window: &mut Window, cx: &mut Context<Self>) {
        let at = component::input::Position::new(line.saturating_sub(1) as u32, 0);
        self.editor
            .update(cx, |e, cx| e.set_cursor_position(at, window, cx));
    }

    /// Selects what a finding is about.
    pub fn go_to_finding(&mut self, k: usize, window: &mut Window, cx: &mut Context<Self>) {
        let Some(f) = self.findings.get(k).cloned() else {
            return;
        };
        if self.doc.error().is_some() {
            self.middle = Middle::Text;
        }
        let o = self.doc.outline();
        let block = if o.section(&f.path).is_some() {
            f.path.clone()
        } else {
            parent(&f.path).to_string()
        };
        if self.middle == Middle::Text {
            self.go_to_line(f.line, window, cx);
        }
        self.selected = block;
        self.left = Left::Model;
        self.make_rows(window, cx);
        cx.notify();
    }

    /// Puts the proposed name in the place of the wrong one.
    pub fn repair(&mut self, k: usize, window: &mut Window, cx: &mut Context<Self>) {
        let Some(f) = self.findings.get(k).cloned() else {
            return;
        };
        let Some(new) = f.proposal else {
            return;
        };
        let o = self.doc.outline();
        let done = if o.section(&f.path).is_some() {
            self.doc.rename_block(&f.path, &new, &[]).map(|_| ())
        } else if leaf(&f.path) == "type" || self.param(&f.path).is_some() {
            self.doc.set(&f.path, Some(&new))
        } else {
            // the name of a parameter is wrong, its value stays
            let value = self.doc.value(&f.path).unwrap_or_default();
            let path = match parent(&f.path) {
                "" => new,
                p => format!("{p}/{new}"),
            };
            (self.doc.set(&f.path, None)).and_then(|_| self.doc.set(&path, Some(&value)))
        };
        self.edited(done, window, cx);
    }

    pub fn param(&self, path: &str) -> Option<&Param> {
        let block = parent(path);
        let class = self.doc.class(block);
        (self.syntax.params_of(block, class.as_deref()))
            .into_iter()
            .find(|p| p.name == leaf(path))
    }

    fn edited(&mut self, done: Result<(), String>, window: &mut Window, cx: &mut Context<Self>) {
        match done {
            Ok(()) => self.changed(true, window, cx),
            Err(e) => self.problem(&e, window, cx),
        }
    }

    /// Changes one parameter; an empty text takes it out of the input.
    pub fn set(&mut self, path: &str, value: &str, window: &mut Window, cx: &mut Context<Self>) {
        let before = self.doc.value(path);
        let new = Some(value).filter(|v| !v.trim().is_empty());
        if before.as_deref() == new {
            return;
        }
        let done = self.doc.set(path, new);
        self.edited(done, window, cx);
    }

    /// The parameters of the selected block: those that are set, those that must be, and with
    /// `show_all` or a filter the others. Fields that stay keep their state.
    pub fn make_rows(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let block = self.selected.clone();
        let filter = self.param_filter.read(cx).value().trim().to_lowercase();
        let class = self.doc.class(&block);
        let mut wanted: Vec<(String, Option<Param>)> = Vec::new();
        let known = self.syntax.params_of(&block, class.as_deref());
        let join = |n: &str| {
            if block.is_empty() {
                n.to_string()
            } else {
                format!("{block}/{n}")
            }
        };
        let hidden = ["type", "active", "inactive"];
        for p in &known {
            let path = join(&p.name);
            let set = self.doc.outline().field(&path).is_some();
            let show = if filter.is_empty() {
                set || p.required || (self.show_all && !p.deprecated)
            } else {
                p.name.to_lowercase().contains(&filter) || p.doc.to_lowercase().contains(&filter)
            };
            if show && !hidden.contains(&p.name.as_str()) {
                wanted.push((path, Some((*p).clone())));
            }
        }
        let own = self.doc.outline().params(&block).map(|f| f.path.clone());
        let own: Vec<String> = own.collect();
        for path in own {
            let name = path[block.len()..].trim_start_matches('/');
            if !hidden.contains(&name) && !wanted.iter().any(|w| w.0 == path) && filter.is_empty() {
                wanted.push((path, None));
            }
        }
        // main parameters first, groups after them
        let group = |p: &Option<Param>| p.as_ref().map_or(String::new(), |p| p.group.clone());
        wanted.sort_by_key(|(_, p)| (group(p), !p.as_ref().is_some_and(|p| p.required)));
        let mut old: BTreeMap<String, Row> =
            self.rows.drain(..).map(|r| (r.path.clone(), r)).collect();
        for (path, param) in wanted {
            let value = self.doc.value(&path).unwrap_or_default();
            let row = match old.remove(&path) {
                Some(mut r) => {
                    r.param = param;
                    if r.input.read(cx).value() != value.as_str() {
                        (r.input).update(cx, |i, cx| i.set_value(value, window, cx));
                        r.error = None;
                    }
                    r
                }
                None => self.new_row(path, param, value, window, cx),
            };
            self.rows.push(row);
        }
        cx.notify();
    }

    fn new_row(
        &mut self,
        path: String,
        param: Option<Param>,
        value: String,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Row {
        let hint = match &param {
            Some(p) if p.required => "required".to_string(),
            Some(p) => p.default.clone().unwrap_or_default(),
            None => String::new(),
        };
        let input = cx.new(|cx| {
            InputState::new(window, cx)
                .placeholder(hint)
                .default_value(value)
        });
        let name = path.clone();
        let events = cx.subscribe_in(
            &input,
            window,
            move |this, input, e: &InputEvent, window, cx| {
                let value = input.read(cx).value().to_string();
                match e {
                    InputEvent::Change => {
                        if let Some(r) = this.rows.iter_mut().find(|r| r.path == name) {
                            r.error = (r.param.as_ref())
                                .filter(|_| !value.trim().is_empty())
                                .and_then(|p| check::check_value(p, &value));
                            cx.notify();
                        }
                    }
                    InputEvent::PressEnter { .. } | InputEvent::Blur => {
                        this.set(&name, &value, window, cx);
                    }
                    InputEvent::Focus => {}
                }
            },
        );
        Row {
            path,
            param,
            input,
            error: None,
            _events: events,
        }
    }

    /// Takes over what is typed but not yet confirmed.
    fn commit(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let typed: Vec<(String, String)> = (self.rows.iter())
            .map(|r| (r.path.clone(), r.input.read(cx).value().to_string()))
            .collect();
        for (path, value) in typed {
            self.set(&path, &value, window, cx);
        }
    }

    pub fn undo(&mut self, back: bool, window: &mut Window, cx: &mut Context<Self>) {
        let done = if back {
            self.doc.undo()
        } else {
            self.doc.redo()
        };
        if done {
            self.changed(true, window, cx);
        }
    }

    /// Adds to the selected block, or to the nearest one around it that takes blocks.
    pub fn add(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let mut at = self.selected.clone();
        while !at.is_empty()
            && !self.syntax.takes_named(&at)
            && self.syntax.fixed_children(&at).is_empty()
        {
            at = parent(&at).to_string();
        }
        self.ask_for(Purpose::Add(at), window, cx);
    }

    pub fn remove(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let path = self.selected.clone();
        if path.is_empty() {
            return;
        }
        let done = self.doc.remove_block(&path);
        self.edited(done, window, cx);
    }

    pub fn duplicate(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let path = self.selected.clone();
        if path.is_empty() {
            return;
        }
        let name = self.doc.free_name(parent(&path), leaf(&path));
        match self.doc.copy_block(&path, &name) {
            Ok(new) => {
                self.selected = new;
                self.changed(true, window, cx);
            }
            Err(e) => self.problem(&e, window, cx),
        }
    }

    pub fn rename(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let path = self.selected.clone();
        if !path.is_empty() {
            self.ask_for(Purpose::Rename(path), window, cx);
        }
    }

    pub fn toggle_active(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let path = self.selected.clone();
        if !path.is_empty() {
            let on = self.doc.is_active(&path);
            let done = self.doc.set_active(&path, !on);
            self.edited(done, window, cx);
        }
    }

    pub fn shift(&mut self, down: bool, window: &mut Window, cx: &mut Context<Self>) {
        let path = self.selected.clone();
        let done = self.doc.move_block(&path, down);
        self.edited(done, window, cx);
    }

    // ---- files ----

    pub fn save(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.save_then(window, cx, |_, _, _| {});
    }

    fn save_then(
        &mut self,
        window: &mut Window,
        cx: &mut Context<Self>,
        then: impl FnOnce(&mut Self, &mut Window, &mut Context<Self>) + 'static,
    ) {
        self.commit(window, cx);
        let Some(file) = self.file.clone() else {
            self.ask_for(Purpose::SaveAs, window, cx);
            return;
        };
        let text = self.doc.text().to_string();
        if !self.form.entries.is_empty() {
            let ask = Ask::Write {
                file: file_of(&file),
                text: self.form.to_text(),
            };
            self.ask(ask, window, cx, |this, a, window, cx| {
                if let Err(e) = a {
                    this.problem(&e, window, cx);
                }
            });
        }
        let ask = Ask::Write {
            file,
            text: text.clone(),
        };
        self.ask(ask, window, cx, move |this, a, window, cx| match a {
            Ok(_) => {
                // typing may have gone on in the meantime
                if this.doc.text() == text {
                    this.doc.mark_saved();
                }
                this.list(this.folder.clone(), window, cx);
                cx.notify();
                then(this, window, cx);
            }
            Err(e) => this.problem(&e, window, cx),
        });
    }

    fn save_as(&mut self, file: String, window: &mut Window, cx: &mut Context<Self>) {
        self.file = Some(file.clone());
        window.set_window_title(&format!("{file} · MOOSE-RS"));
        self.save(window, cx);
        self.refresh_versions(window, cx);
    }

    // ---- the solver ----

    pub fn check(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.commit(window, cx);
        let Some(file) = self.file.clone() else {
            return;
        };
        let text = self.doc.text().to_string();
        self.busy = Some("checking");
        self.bottom = Bottom::Messages;
        cx.notify();
        let ask = Ask::Check {
            file,
            text: text.clone(),
        };
        self.ask(ask, window, cx, move |this, a, window, cx| {
            this.busy = None;
            match a {
                Ok(Answer::Checked(c)) if this.doc.text() == text => this.verdict = Some(c),
                Ok(_) => {}
                Err(e) => this.problem(&e, window, cx),
            }
            cx.notify();
        });
    }

    pub fn mesh(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.commit(window, cx);
        let Some(file) = self.file.clone() else {
            return;
        };
        let text = self.doc.text().to_string();
        self.busy = Some("making the mesh");
        cx.notify();
        let ask = Ask::Mesh { file, text };
        self.ask(ask, window, cx, |this, a, window, cx| {
            this.busy = None;
            match a {
                Ok(Answer::File(f)) => {
                    this.main = Main::Graphics;
                    this.stage.update(cx, |s, cx| {
                        s.style.edges = true;
                        s.load(f, window, cx);
                    });
                }
                Ok(_) => {}
                Err(e) => {
                    this.verdict = Some(Checked {
                        ok: false,
                        output: e,
                    });
                    this.bottom = Bottom::Messages;
                }
            }
            cx.notify();
        });
    }

    pub fn running(&self) -> Option<&Run> {
        self.runs.iter().find(|r| !r.state.is_over())
    }
    pub fn shown_run(&self) -> Option<&Run> {
        self.runs.iter().find(|r| Some(r.id) == self.run)
    }

    pub fn solve(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.commit(window, cx);
        let errors = self
            .findings
            .iter()
            .filter(|f| f.level == Level::Error)
            .count();
        if errors > 0 && self.doc.error().is_some() {
            self.bottom = Bottom::Messages;
            self.problem("The input cannot be read; see the messages", window, cx);
            return;
        }
        self.save_then(window, cx, |this, window, cx| {
            let ask = Ask::Run {
                file: this.file.clone().unwrap_or_default(),
                options: this.options.clone(),
            };
            this.ask(ask, window, cx, |this, a, window, cx| match a {
                Ok(Answer::Started(id)) => {
                    this.bottom = Bottom::Convergence;
                    this.follow(id, window, cx);
                }
                Ok(_) => {}
                Err(e) => this.problem(&e, window, cx),
            });
        });
    }

    pub fn stop(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(run) = self.running().map(|r| r.id) else {
            return;
        };
        self.ask(Ask::Stop { run }, window, cx, |this, a, window, cx| {
            if let Err(e) = a {
                this.problem(&e, window, cx);
            }
        });
    }

    /// Shows a run, and as long as it lasts its progress.
    pub fn follow(&mut self, id: RunId, window: &mut Window, cx: &mut Context<Self>) {
        self.run = Some(id);
        self.log.clear();
        self.next_line = 0;
        self.convergence
            .update(cx, |c, cx| c.set(Chart::default(), cx));
        cx.notify();
        cx.spawn_in(window, async move |this, cx| {
            let mut steps = 0;
            loop {
                let Ok(answer) = this.update(cx, |this, _| {
                    (this.run == Some(id)).then(|| {
                        this.backend.ask(Ask::Follow {
                            run: id,
                            from: this.next_line,
                        })
                    })
                }) else {
                    break;
                };
                // another run is shown now
                let Some(answer) = answer else { break };
                let answer = answer.await;
                let on = this.update_in(cx, |this, window, cx| match answer {
                    Ok(Answer::Followed(f)) if this.run == Some(id) => {
                        this.take_progress(f, &mut steps, window, cx)
                    }
                    Ok(_) => false,
                    Err(e) => {
                        this.problem(&e, window, cx);
                        false
                    }
                });
                if !on.unwrap_or(false) {
                    break;
                }
                cx.background_executor()
                    .timer(Duration::from_millis(200))
                    .await;
            }
        })
        .detach();
    }

    /// Returns whether the run goes on.
    fn take_progress(
        &mut self,
        f: Followed,
        steps: &mut usize,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> bool {
        let run = f.run;
        // a long log comes in several parts
        let over = run.state.is_over() && f.lines.is_empty();
        self.next_line = f.first + f.lines.len();
        self.log.extend(f.lines.into_iter().map(SharedString::from));
        self.log_scroll.scroll_to_bottom();
        // of a long run the last iterations tell most; all of them are in the log
        const SHOWN: usize = 60;
        let mut points = run.progress.residuals();
        let x_label = if points.len() > SHOWN {
            points.drain(..points.len() - SHOWN);
            format!("iteration, the last {SHOWN}")
        } else {
            "iteration, over all steps".to_string()
        };
        let residuals = Series {
            name: "nonlinear residual".into(),
            points,
        };
        self.convergence.update(cx, |c, cx| {
            let chart = Chart {
                x_label,
                series: vec![residuals],
                log_y: true,
                dots: true,
                ..Chart::default()
            };
            c.set(chart, cx);
        });
        // results are read again after each step, and at the end
        if over || run.progress.step() != *steps {
            *steps = run.progress.step();
            for file in &run.files {
                if file.ends_with(".csv") {
                    self.read_table(file.clone(), true, window, cx);
                }
            }
            if over && let Some(file) = run.files.iter().find(|f| !f.ends_with(".csv")) {
                let file = file.clone();
                self.stage.update(cx, |s, cx| s.load(file, window, cx));
            }
        }
        if over {
            let name = run.file.clone();
            match run.state {
                State::Finished => window.push_notification(
                    Notification::success(format!("{name} is solved in {:.1} s", run.seconds)),
                    cx,
                ),
                State::Failed => {
                    self.bottom = Bottom::Messages;
                    window.push_notification(Notification::error(format!("{name} failed")), cx);
                }
                _ => {}
            }
            self.list(self.folder.clone(), window, cx);
        }
        match self.runs.iter_mut().find(|r| r.id == run.id) {
            Some(r) => *r = run,
            None => self.runs.insert(0, run),
        }
        cx.notify();
        !over
    }

    pub fn refresh_runs(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.ask(Ask::Runs, window, cx, |this, a, window, cx| {
            if let Ok(Answer::Runs(mut r)) = a {
                r.sort_by_key(|r| std::cmp::Reverse(r.id));
                this.runs = r;
                cx.notify();
            }
            this.refresh_studies(window, cx);
        });
    }

    /// Shows a run of the list with its results.
    pub fn show_run(&mut self, id: RunId, window: &mut Window, cx: &mut Context<Self>) {
        self.follow(id, window, cx);
    }

    // ---- curves ----

    pub fn read_table(
        &mut self,
        file: String,
        show: bool,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        let ask = Ask::Table { file: file.clone() };
        self.ask(ask, window, cx, move |this, a, _, cx| {
            // a table that the solver has just begun may not be readable yet
            let Ok(Answer::Table(t)) = a else { return };
            // a table read while the solver began it may have had no columns yet
            let new = (this.tables.get(&file)).is_none_or(|old| old.names != t.names);
            if new && show {
                let x = t.names.get(t.default_x()).cloned();
                for n in t.names.iter().filter(|n| Some(*n) != x.as_ref()).take(8) {
                    this.plotted.insert((file.clone(), n.clone()));
                }
            }
            this.tables.insert(file, t);
            this.plot(cx);
        });
    }

    pub fn curve_chart(&self) -> Chart {
        if let Some(l) = &self.line {
            return Chart {
                x_label: "distance along the line".into(),
                series: vec![l.clone()],
                log_y: self.log_y,
                ..Chart::default()
            };
        }
        let mut series = Vec::new();
        let several = self
            .plotted
            .iter()
            .map(|p| &p.0)
            .collect::<BTreeSet<_>>()
            .len()
            > 1;
        let mut x_label = self.x_axis.clone();
        for (file, column) in &self.plotted {
            let Some(t) = self.tables.get(file) else {
                continue;
            };
            let own = t.names.get(t.default_x());
            let x = self.x_axis.as_ref().filter(|x| t.names.contains(x)).or(own);
            let (Some(x), Some(y)) = (x, t.column(column)) else {
                continue;
            };
            x_label.get_or_insert_with(|| x.clone());
            let Some(xs) = t.column(x) else { continue };
            let name = if several {
                let short = file.rsplit('/').next().unwrap_or(file);
                format!("{column} · {}", short.trim_end_matches(".csv"))
            } else {
                column.clone()
            };
            let points = xs.iter().zip(y).map(|(&x, &y)| [x, y]).collect();
            series.push(Series { name, points });
        }
        series.extend(self.history.clone());
        Chart {
            x_label: x_label.unwrap_or_else(|| "time".into()),
            series,
            log_y: self.log_y,
            ..Chart::default()
        }
    }

    pub fn plot(&mut self, cx: &mut Context<Self>) {
        let chart = self.curve_chart();
        self.curves.update(cx, |c, cx| c.set(chart, cx));
        cx.notify();
    }

    pub fn export_curves(&mut self, csv: bool, cx: &mut Context<Self>) {
        let chart = self.curve_chart();
        let (name, text) = if csv {
            // each curve has its own abscissa
            let mut t = Table::default();
            let n = chart
                .series
                .iter()
                .map(|s| s.points.len())
                .max()
                .unwrap_or(0);
            for s in &chart.series {
                for (k, head) in [chart.x_label.as_str(), s.name.as_str()]
                    .into_iter()
                    .enumerate()
                {
                    t.names.push(head.to_string());
                    let v = |i: usize| s.points.get(i).map_or(f64::NAN, |p| p[k]);
                    t.columns.push((0..n).map(v).collect());
                }
            }
            ("curves.csv", t.to_csv())
        } else {
            ("curves.svg", chart.to_svg(900., 520.))
        };
        self.backend.export(name, text.into_bytes(), cx);
    }

    // ---- studies ----

    pub fn add_sweep(&mut self, path: String, window: &mut Window, cx: &mut Context<Self>) {
        self.main = Main::Study;
        if self.sweeps.iter().any(|s| s.path == path) {
            return;
        }
        let mut now = self.doc.value(&path).unwrap_or_default();
        // a study needs more than one value; a fifth to both sides is a start
        if let Ok(v) = now.parse::<f64>()
            && v != 0.0
        {
            // counts, such as numbers of elements, stay whole
            let near = |f: f64| match now.parse::<i64>() {
                Ok(_) => label((v * f).round()),
                Err(_) => label(v * f),
            };
            let (a, b) = (near(0.8), near(1.2));
            if a != now && b != now {
                now = format!("{a} {now} {b}");
            }
        }
        let input = cx.new(|cx| {
            InputState::new(window, cx)
                .placeholder("1 2 3, or from:to:number, or from:to:number log")
                .default_value(now)
        });
        let events = cx.subscribe(&input, |_, _, _: &InputEvent, cx| cx.notify());
        self.sweeps.push(SweepRow {
            path,
            input,
            _events: events,
        });
        cx.notify();
    }

    pub fn study(&self, cx: &App) -> Result<Study, String> {
        let sweeps = self.sweeps.iter().map(|s| {
            let v = values(s.input.read(cx).value().as_ref())
                .map_err(|e| format!("{}: {e}", s.path))?;
            Ok(Sweep {
                path: s.path.clone(),
                values: v,
            })
        });
        Ok(Study {
            sweeps: sweeps.collect::<Result<_, String>>()?,
            together: self.together,
        })
    }

    pub fn start_study(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let study = match self.study(cx).and_then(|s| s.cases().map(|_| s)) {
            Ok(s) => s,
            Err(e) => {
                self.problem(&e, window, cx);
                return;
            }
        };
        self.save_then(window, cx, move |this, window, cx| {
            let ask = Ask::StartStudy {
                file: this.file.clone().unwrap_or_default(),
                study,
                options: this.options.clone(),
            };
            this.ask(ask, window, cx, |this, a, window, cx| match a {
                Ok(_) => this.follow_studies(window, cx),
                Err(e) => this.problem(&e, window, cx),
            });
        });
    }

    fn refresh_studies(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.ask(Ask::Studies, window, cx, |this, a, window, cx| {
            if let Ok(Answer::Studies(s)) = a {
                let on = s.iter().any(is_open);
                this.take_studies(s, cx);
                if on {
                    this.follow_studies(window, cx);
                }
            }
        });
    }

    fn follow_studies(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        cx.spawn_in(window, async move |this, cx| {
            loop {
                let Ok(answer) = this.update(cx, |this, _| this.backend.ask(Ask::Studies)) else {
                    break;
                };
                let answer = answer.await;
                let on = this.update(cx, |this, cx| match answer {
                    Ok(Answer::Studies(s)) => {
                        let on = s.iter().any(is_open);
                        this.take_studies(s, cx);
                        on
                    }
                    _ => false,
                });
                if !on.unwrap_or(false) {
                    break;
                }
                cx.background_executor()
                    .timer(Duration::from_millis(500))
                    .await;
            }
            this.update_in(cx, |this, window, cx| {
                this.ask(Ask::Runs, window, cx, |this, a, _, cx| {
                    if let Ok(Answer::Runs(mut r)) = a {
                        r.sort_by_key(|r| std::cmp::Reverse(r.id));
                        this.runs = r;
                        cx.notify();
                    }
                });
            })
            .ok();
        })
        .detach();
    }

    fn take_studies(&mut self, s: Vec<StudyState>, cx: &mut Context<Self>) {
        self.studies = s;
        self.plot_study(cx);
        cx.notify();
    }

    pub fn plot_study(&mut self, cx: &mut Context<Self>) {
        let Some(s) = self.studies.last() else {
            return;
        };
        let t = s.table();
        let n = s.study.sweeps.len();
        let x = (self.study_x.as_ref()).filter(|x| t.names[..n].contains(x));
        let Some(x) = x.or(t.names.first()).cloned() else {
            return;
        };
        let xs = t.column(&x).unwrap_or(&[]).to_vec();
        let series = t.names.iter().zip(&t.columns).skip(n).map(|(name, y)| {
            let mut points: Vec<[f64; 2]> = xs.iter().zip(y).map(|(&x, &y)| [x, y]).collect();
            points.sort_by(|a, b| a[0].total_cmp(&b[0]));
            Series {
                name: name.clone(),
                points,
            }
        });
        let chart = Chart {
            series: series.collect(),
            x_label: x,
            dots: true,
            ..Chart::default()
        };
        self.study_chart.update(cx, |c, cx| c.set(chart, cx));
    }

    // ---- versions ----

    pub fn refresh_versions(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(file) = self.file.clone() else {
            return;
        };
        self.ask(Ask::Versions { file }, window, cx, |this, a, _, cx| {
            if let Ok(Answer::Versions(v)) = a {
                this.versions = v;
                cx.notify();
            }
        });
    }

    fn keep_version(&mut self, note: String, window: &mut Window, cx: &mut Context<Self>) {
        self.commit(window, cx);
        let Some(file) = self.file.clone() else {
            self.problem("Save the input first", window, cx);
            return;
        };
        let text = self.doc.text().to_string();
        let ask = Ask::SaveVersion { file, text, note };
        self.ask(ask, window, cx, |this, a, window, cx| match a {
            Ok(_) => {
                this.main = Main::Versions;
                this.refresh_versions(window, cx);
            }
            Err(e) => this.problem(&e, window, cx),
        });
    }

    pub fn compare_version(&mut self, number: usize, window: &mut Window, cx: &mut Context<Self>) {
        let file = self.file.clone().unwrap_or_default();
        self.ask(
            Ask::ReadVersion { file, number },
            window,
            cx,
            move |this, a, window, cx| match a {
                Ok(Answer::Version(v)) => {
                    let d = compare(&Document::new(v.text.as_str()), &this.doc);
                    this.compared = Some((number, v.text, d));
                    cx.notify();
                }
                Ok(_) => {}
                Err(e) => this.problem(&e, window, cx),
            },
        );
    }

    /// Brings back the text of the version compared; this can be undone.
    pub fn restore_version(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if let Some((_, text, _)) = self.compared.take() {
            self.doc.set_text(text);
            self.changed(true, window, cx);
        }
    }

    // ---- appearance ----

    pub fn toggle_theme(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let mode = if cx.theme().is_dark() {
            ThemeMode::Light
        } else {
            ThemeMode::Dark
        };
        Theme::change(mode, Some(window), cx);
        crate::own_fonts(cx);
        let dark = cx.theme().is_dark();
        self.stage.update(cx, |s, cx| s.set_dark(dark, cx));
        self.colour_text(cx);
        cx.notify();
    }

    pub fn toggle_app(&mut self, cx: &mut Context<Self>) {
        self.app_mode = !self.app_mode;
        if self.app_mode {
            self.main = Main::Graphics;
        }
        cx.notify();
    }

    // ---- the overlay ----

    pub fn ask_for(&mut self, purpose: Purpose, window: &mut Window, cx: &mut Context<Self>) {
        let start = match &purpose {
            Purpose::Rename(b) => leaf(b).to_string(),
            Purpose::SaveAs => self.file.clone().unwrap_or_else(|| "model.i".into()),
            Purpose::NewFile => match self.folder.as_str() {
                "" => "model.i".into(),
                f => format!("{f}/model.i"),
            },
            _ => String::new(),
        };
        let hint = if purpose.is_prompt() {
            ""
        } else {
            "Type to search"
        };
        let input = cx.new(|cx| {
            InputState::new(window, cx)
                .placeholder(hint)
                .default_value(start)
        });
        let events = cx.subscribe_in(
            &input,
            window,
            |this, _, e: &InputEvent, window, cx| match e {
                InputEvent::Change => this.find_picks(cx),
                InputEvent::PressEnter { .. } => this.confirm(window, cx),
                _ => {}
            },
        );
        input.update(cx, |i, cx| i.focus(window, cx));
        self.overlay = Some(Overlay {
            purpose,
            input,
            picks: Vec::new(),
            selected: 0,
            error: None,
            list: UniformListScrollHandle::new(),
            pending: None,
            _events: events,
        });
        self.find_picks(cx);
    }

    fn pending(&mut self, act: Act, window: &mut Window, cx: &mut Context<Self>) {
        self.ask_for(Purpose::Unsaved, window, cx);
        if let Some(o) = &mut self.overlay {
            o.pending = Some(act);
        }
        self.find_picks(cx);
    }

    pub fn close_overlay(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if self.overlay.take().is_some() {
            window.focus(&self.focus, cx);
            cx.notify();
        }
    }

    pub fn move_pick(&mut self, by: isize, cx: &mut Context<Self>) {
        if let Some(o) = &mut self.overlay
            && !o.picks.is_empty()
        {
            let n = o.picks.len() as isize;
            o.selected = (o.selected as isize + by).rem_euclid(n) as usize;
            o.list.scroll_to_item(o.selected, ScrollStrategy::Nearest);
            cx.notify();
        }
    }

    fn find_picks(&mut self, cx: &mut Context<Self>) {
        let Some(o) = &self.overlay else { return };
        let text = o.input.read(cx).value().trim().to_lowercase();
        let picks = self.picks(
            &o.purpose,
            o.pending.clone(),
            &text,
            cx.platform_info().is_mac(),
        );
        if let Some(o) = &mut self.overlay {
            (o.picks, o.selected, o.error) = (picks, 0, None);
        }
        cx.notify();
    }

    fn picks(&self, purpose: &Purpose, pending: Option<Act>, text: &str, mac: bool) -> Vec<Pick> {
        let words: Vec<&str> = text.split_whitespace().collect();
        let fits = |s: &str| {
            let s = s.to_lowercase();
            words.iter().all(|w| s.contains(w))
        };
        let pick = |title: String, detail: String, note: &str, act: Act| Pick {
            title,
            detail,
            note: note.into(),
            act,
        };
        let missing = |absent: bool| if absent { "not in this solver" } else { "" };
        match purpose {
            Purpose::Commands => {
                let mut all: Vec<Pick> = (COMMANDS.iter())
                    .filter(|c| fits(c.0) || (!text.is_empty() && fits(c.1)))
                    .map(|c| {
                        pick(
                            c.0.into(),
                            c.1.into(),
                            &key_name(c.2, mac),
                            Act::Command(c.3),
                        )
                    })
                    .collect();
                if !text.is_empty() {
                    let blocks = self.doc.outline().sections.iter().filter(|s| fits(&s.path));
                    all.extend(blocks.take(30).map(|s| {
                        let class = self.doc.class(&s.path).unwrap_or_default();
                        pick(
                            format!("Go to {}", s.path),
                            class,
                            "block",
                            Act::Select(s.path.clone()),
                        )
                    }));
                    let mut found: Vec<_> = (self.syntax.classes.iter())
                        .filter(|(n, c)| !c.absent && fits(n))
                        .collect();
                    // names that begin with the text come first, short ones before long ones
                    found.sort_by_key(|(n, _)| {
                        let begins = words
                            .first()
                            .is_some_and(|w| n.to_lowercase().starts_with(w));
                        (!begins, n.len())
                    });
                    for (name, c) in found.into_iter().take(30) {
                        // the block that takes objects of this type
                        let at =
                            self.syntax.blocks.iter().find(|(p, b)| {
                                p.ends_with("/*") && b.types.iter().any(|t| t == name)
                            });
                        if let Some((p, _)) = at {
                            let at = p.trim_end_matches("/*").to_string();
                            let title = format!("Add {name}");
                            let act = Act::Add(at.clone(), Some(name.clone()));
                            all.push(pick(title, c.doc.clone(), &at, act));
                        }
                    }
                }
                all
            }
            Purpose::Add(at) => {
                let mut all = Vec::new();
                for f in self.syntax.fixed_children(at) {
                    let path = if at.is_empty() {
                        f.to_string()
                    } else {
                        format!("{at}/{f}")
                    };
                    if fits(f) && self.doc.outline().section(&path).is_none() {
                        let act = Act::AddFixed(at.clone(), f.to_string());
                        all.push(pick(f.to_string(), "Block".into(), "", act));
                    }
                }
                if !at.is_empty() && self.syntax.takes_named(at) {
                    let inner = format!("{at}/*");
                    let choices = self.syntax.choices(&inner, text);
                    if choices.is_empty() && text.is_empty() {
                        let act = Act::Add(at.clone(), None);
                        all.push(pick("Block without a type".into(), String::new(), "", act));
                    }
                    all.extend(choices.into_iter().map(|(n, c)| {
                        let act = Act::Add(at.clone(), Some(n.to_string()));
                        pick(n.to_string(), c.doc.clone(), missing(c.absent), act)
                    }));
                }
                all
            }
            Purpose::SetType(at) => (self.syntax.choices(at, text).into_iter())
                .map(|(n, c)| {
                    let act = Act::SetType(at.clone(), n.to_string());
                    pick(n.to_string(), c.doc.clone(), missing(c.absent), act)
                })
                .collect(),
            Purpose::Sweep => {
                let all = self.doc.outline().fields.iter();
                all.filter(|f| fits(&f.path) && leaf(&f.path) != "type")
                    .filter_map(|f| {
                        let v = self.doc.value(&f.path)?;
                        v.parse::<f64>().ok()?;
                        Some(pick(
                            f.path.clone(),
                            format!("now {v}"),
                            "",
                            Act::Sweep(f.path.clone()),
                        ))
                    })
                    .collect()
            }
            Purpose::Unsaved => {
                let act = Box::new(pending.unwrap_or(Act::Close));
                vec![
                    pick(
                        "Save and go on".into(),
                        String::new(),
                        "",
                        Act::SaveFirst(act.clone()),
                    ),
                    pick(
                        "Go on without saving".into(),
                        "The changes are lost".into(),
                        "",
                        Act::Discard(act),
                    ),
                    pick("Cancel".into(), String::new(), "", Act::Close),
                ]
            }
            Purpose::CompareRuns => {
                let done: Vec<(&Run, &String)> = (self.runs.iter())
                    .filter_map(|r| Some((r, r.files.iter().find(|f| !f.ends_with(".csv"))?)))
                    .collect();
                let mut all = Vec::new();
                for (i, a) in done.iter().enumerate() {
                    for b in &done[i + 1..] {
                        let title = format!("Run {} and run {}", a.0.id, b.0.id);
                        let detail = format!("{} · {}", a.1, b.1);
                        if fits(&title) || fits(&detail) {
                            let act = Act::CompareRuns(a.1.clone(), b.1.clone());
                            all.push(pick(title, detail, "", act));
                        }
                    }
                }
                all.truncate(200);
                all
            }
            _ => Vec::new(),
        }
    }

    /// The return key in the overlay.
    pub fn confirm(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(o) = &self.overlay else { return };
        if !o.purpose.is_prompt() {
            if let Some(p) = o.picks.get(o.selected).cloned() {
                self.close_overlay(window, cx);
                self.act(p.act, window, cx);
            }
            return;
        }
        let text = o.input.read(cx).value().trim().to_string();
        let purpose = o.purpose.clone();
        let file = |t: &str| {
            if t.ends_with(".i") {
                t.to_string()
            } else {
                format!("{t}.i")
            }
        };
        let wrong = match &purpose {
            Purpose::Note => None,
            _ if text.is_empty() => Some("a name is needed".to_string()),
            Purpose::Rename(b) => {
                let refs = check::references(&self.doc, &self.syntax, b);
                match self.doc.rename_block(b, &text, &refs) {
                    Ok(new) => {
                        self.selected = new;
                        None
                    }
                    Err(e) => Some(e),
                }
            }
            _ => None,
        };
        if wrong.is_some() {
            if let Some(o) = &mut self.overlay {
                o.error = wrong;
            }
            cx.notify();
            return;
        }
        self.close_overlay(window, cx);
        match purpose {
            Purpose::Rename(_) => self.changed(true, window, cx),
            Purpose::SaveAs => self.save_as(file(&text), window, cx),
            Purpose::NewFile => self.new_file(file(&text), window, cx),
            Purpose::Note => self.keep_version(text, window, cx),
            _ => {}
        }
    }

    fn new_file(&mut self, file: String, window: &mut Window, cx: &mut Context<Self>) {
        // an input that exists is opened, never overwritten
        let ask = Ask::Read { file: file.clone() };
        self.ask(ask, window, cx, move |this, a, window, cx| {
            if a.is_ok() {
                this.open(file, window, cx);
                return;
            }
            let ask = Ask::Write {
                file: file.clone(),
                text: START.into(),
            };
            this.ask(ask, window, cx, move |this, a, window, cx| match a {
                Ok(_) => {
                    this.list(this.folder.clone(), window, cx);
                    this.open(file, window, cx);
                }
                Err(e) => this.problem(&e, window, cx),
            });
        });
    }

    pub fn act(&mut self, act: Act, window: &mut Window, cx: &mut Context<Self>) {
        match act {
            Act::Command(f) => f(self, window, cx),
            Act::Select(p) => self.select(p, window, cx),
            Act::Add(at, class) => {
                let base = match &class {
                    Some(c) => c.to_lowercase(),
                    None => "new".into(),
                };
                let name = self.doc.free_name(&at, &base);
                match self.doc.add_block(&at, &name, class.as_deref()) {
                    Ok(p) => self.select_new(p, window, cx),
                    Err(e) => self.problem(&e, window, cx),
                }
            }
            Act::AddFixed(at, name) => match self.doc.add_block(&at, &name, None) {
                Ok(p) => self.select_new(p, window, cx),
                Err(e) => self.problem(&e, window, cx),
            },
            Act::OpenFile(f) => self.open_file(f, window, cx),
            Act::SaveFirst(next) => {
                self.save_then(window, cx, move |this, window, cx| {
                    this.act(*next, window, cx)
                });
            }
            Act::Discard(next) => {
                self.doc.mark_saved();
                self.act(*next, window, cx);
            }
            Act::SetType(at, class) => {
                let done = self.doc.set(&format!("{at}/type"), Some(&class));
                self.edited(done, window, cx);
            }
            Act::Sweep(p) => self.add_sweep(p, window, cx),
            Act::CompareRuns(file, other) => {
                let title = format!("{file} and {other}");
                let ask = Ask::Difference { file, other };
                self.main = Main::Versions;
                self.ask(ask, window, cx, move |this, a, window, cx| match a {
                    Ok(Answer::Difference(d)) => {
                        this.run_difference = Some((title, d));
                        cx.notify();
                    }
                    Ok(_) => {}
                    Err(e) => this.problem(&e, window, cx),
                });
            }
            Act::Close => {}
        }
    }

    fn select_new(&mut self, path: String, window: &mut Window, cx: &mut Context<Self>) {
        self.selected = path;
        self.left = Left::Model;
        if self.middle == Middle::Form {
            self.middle = Middle::Settings;
        }
        self.changed(true, window, cx);
    }

    /// Whether the window may close; asks first if changes would be lost.
    pub fn may_close(&mut self, window: &mut Window, cx: &mut Context<Self>) -> bool {
        self.commit(window, cx);
        if !self.doc.is_changed() {
            return true;
        }
        self.pending(Act::Command(|_, _, cx| cx.quit()), window, cx);
        false
    }
}

fn is_open(s: &StudyState) -> bool {
    s.cases.iter().any(|c| !c.state.is_over())
}
