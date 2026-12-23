// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! How the workbench looks: the command bar, the model with its settings, the results, the
//! messages and the overlay.

use crate::icons::{Logo, logo};
use crate::work::*;
use gpui_kit::TestSupportExt as _;
use gpui_kit::assets::IconName;
use gpui_kit::component::button::{Button, ButtonVariants as _};
use gpui_kit::component::checkbox::Checkbox;
use gpui_kit::component::input::{Editor, Input};
use gpui_kit::component::menu::{ContextMenuExt as _, DropdownMenu as _, PopupMenuItem};
use gpui_kit::component::progress::Progress;
use gpui_kit::component::resizable::{h_resizable, resizable_panel, v_resizable};
use gpui_kit::component::scroll::ScrollableElement as _;
use gpui_kit::component::tab::{Tab, TabBar};
use gpui_kit::component::{
    ActiveTheme as _, Disableable as _, Icon, Selectable as _, Sizable as _,
};
use gpui_kit::prelude::FluentBuilder as _;
use gpui_kit::*;
use mrs_gui_core::chart::label;
use mrs_gui_core::check::{self, Level};
use mrs_gui_core::compare::Change;
use mrs_gui_core::document::leaf;
use mrs_gui_core::protocol::State;
use mrs_gui_core::syntax::{Kind, Param};

type Ctx<'a> = Context<'a, Workbench>;

fn row() -> Div {
    div().flex().items_center()
}
fn column() -> Div {
    div().flex().flex_col()
}
fn icon_button(id: impl Into<ElementId>, icon: IconName, tip: &'static str) -> Button {
    Button::new(id).small().ghost().icon(icon).tooltip(tip)
}

fn state_colour(s: State, cx: &App) -> Hsla {
    let t = cx.theme();
    match s {
        State::Waiting | State::Stopped => t.muted_foreground,
        State::Running => t.info,
        State::Finished => t.success,
        State::Failed => t.danger,
    }
}

fn state_icon(s: State) -> IconName {
    match s {
        State::Waiting => IconName::Clock,
        State::Running => IconName::Play,
        State::Finished => IconName::Check,
        State::Failed => IconName::CircleX,
        State::Stopped => IconName::Square,
    }
}

/// Icon of a top-level block.
fn block_icon(path: &str) -> IconName {
    let top = path.split('/').next().unwrap_or("");
    match top {
        "Mesh" | "Adaptivity" => IconName::Grid3x3,
        "Variables" | "AuxVariables" => IconName::Variable,
        "Kernels" | "AuxKernels" | "Physics" | "DGKernels" | "NodalKernels" => IconName::Sigma,
        "BCs" | "Constraints" | "ThermalContact" => IconName::SquareDashed,
        "ICs" => IconName::Flag,
        "Materials" | "FunctorMaterials" => IconName::Layers,
        "Functions" => IconName::Spline,
        "Executioner" | "Preconditioning" | "Problem" => IconName::Cpu,
        "Postprocessors" | "VectorPostprocessors" | "Reporters" => IconName::ChartLine,
        "Outputs" => IconName::FileOutput,
        _ => IconName::Box,
    }
}

struct Node {
    path: String,
    depth: usize,
    folder: bool,
    class: String,
    active: bool,
    level: Option<Level>,
    /// Its type exists in MOOSE but not in this solver.
    absent: bool,
}

impl Workbench {
    fn nodes(&self, cx: &App) -> Vec<Node> {
        let filter = self.tree_filter.read(cx).value().trim().to_lowercase();
        let mut out = Vec::new();
        for s in &self.doc.outline().sections {
            let class = self.doc.class(&s.path).unwrap_or_default();
            let inside = format!("{}/", s.path);
            if filter.is_empty() {
                let mut up = s.path.as_str();
                let mut hidden = false;
                while let Some((p, _)) = up.rsplit_once('/') {
                    hidden |= self.closed.contains(p);
                    up = p;
                }
                if hidden {
                    continue;
                }
            } else {
                let all = &self.doc.outline().sections;
                let fits = |p: &str, c: &str| {
                    p.to_lowercase().contains(&filter) || c.to_lowercase().contains(&filter)
                };
                let below = all.iter().any(|t| {
                    t.path.starts_with(&inside)
                        && fits(&t.path, &self.doc.class(&t.path).unwrap_or_default())
                });
                if !fits(&s.path, &class) && !below {
                    continue;
                }
            }
            if out.iter().any(|n: &Node| n.path == s.path) {
                continue;
            }
            // a closed block shows what is wrong inside of it
            let closed = self.closed.contains(&s.path);
            let level = (self.findings.iter())
                .filter(|f| {
                    f.path == s.path
                        || f.path
                            .strip_prefix(&inside)
                            .is_some_and(|r| closed || !r.contains('/'))
                })
                .map(|f| f.level)
                .min_by_key(|l| *l != Level::Error);
            out.push(Node {
                depth: s.path.matches('/').count(),
                folder: self
                    .doc
                    .outline()
                    .sections
                    .iter()
                    .any(|t| t.path.starts_with(&inside)),
                active: self.doc.is_active(&s.path),
                absent: self.syntax.classes.get(&class).is_some_and(|c| c.absent),
                path: s.path.clone(),
                class,
                level,
            });
        }
        out
    }

    fn command_bar(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let running = self.running().is_some();
        let ready = self.file.is_some() && self.busy.is_none();
        let name = match &self.file {
            Some(f) => format!("{f}{}", if self.doc.is_changed() { " ●" } else { "" }),
            None => "No input open".into(),
        };
        let me = cx.entity();
        let menu = Button::new("file-menu")
            .small()
            .ghost()
            .icon(IconName::Menu)
            .tooltip("File and view")
            .dropdown_menu(move |menu, _, _| {
                let names = [
                    "New input",
                    "Open folder…",
                    "Save",
                    "Save as…",
                    "Keep a version",
                    "",
                    "Export picture as PNG",
                    "Export curves as CSV",
                    "Export curves as SVG",
                    "",
                    "App view",
                    "Light or dark",
                ];
                names.iter().fold(menu, |menu, n| {
                    let Some(c) = COMMANDS.iter().find(|c| c.0 == *n) else {
                        return menu.separator();
                    };
                    let me = me.clone();
                    let f = c.3;
                    menu.item(PopupMenuItem::new(c.0).on_click(move |_, window, cx| {
                        me.update(cx, |w, cx| f(w, window, cx));
                    }))
                })
            });
        row()
            .h(px(44.))
            .px_3()
            .gap_2()
            .border_b_1()
            .border_color(cx.theme().border)
            .bg(cx.theme().title_bar)
            .child(menu)
            .child(img(logo(Logo::Title)).size(px(24.)).flex_shrink_0())
            .child(div().font_weight(FontWeight::SEMIBOLD).child("MOOSE-RS"))
            .child(
                div()
                    .text_sm()
                    .text_color(cx.theme().muted_foreground)
                    .max_w(px(280.))
                    .truncate()
                    .child(name),
            )
            .child(
                icon_button("save", IconName::Save, "Save")
                    .disabled(!self.doc.is_changed())
                    .on_click(cx.listener(|w, _, win, cx| w.save(win, cx))),
            )
            .child(
                icon_button("undo", IconName::Undo2, "Undo")
                    .disabled(!self.doc.can_undo())
                    .on_click(cx.listener(|w, _, win, cx| w.undo(true, win, cx))),
            )
            .child(
                icon_button("redo", IconName::Redo2, "Redo")
                    .disabled(!self.doc.can_redo())
                    .on_click(cx.listener(|w, _, win, cx| w.undo(false, win, cx))),
            )
            .child(div().flex_1())
            .child(
                Button::new("palette")
                    .small()
                    .outline()
                    .icon(IconName::Search)
                    .label("Search commands, blocks, objects")
                    .on_click(cx.listener(|w, _, win, cx| w.ask_for(Purpose::Commands, win, cx))),
            )
            .child(div().flex_1())
            .children(self.busy.map(|b| {
                div()
                    .text_sm()
                    .text_color(cx.theme().muted_foreground)
                    .child(format!("{b}…"))
            }))
            .child(
                Button::new("check")
                    .small()
                    .ghost()
                    .icon(IconName::ListChecks)
                    .label("Check")
                    .tooltip("Let the solver build the problem without solving")
                    .disabled(!ready)
                    .on_click(cx.listener(|w, _, win, cx| w.check(win, cx))),
            )
            .child(
                Button::new("mesh")
                    .small()
                    .ghost()
                    .icon(IconName::Grid3x3)
                    .label("Mesh")
                    .tooltip("Make the mesh and show it")
                    .disabled(!ready)
                    .on_click(cx.listener(|w, _, win, cx| w.mesh(win, cx))),
            )
            .child(if running {
                Button::new("stop")
                    .small()
                    .danger()
                    .icon(IconName::Square)
                    .label("Stop")
                    .on_click(cx.listener(|w, _, win, cx| w.stop(win, cx)))
            } else {
                Button::new("run")
                    .small()
                    .primary()
                    .icon(IconName::Play)
                    .label("Run")
                    .tooltip("Save and solve")
                    .disabled(!ready)
                    .on_click(cx.listener(|w, _, win, cx| w.solve(win, cx)))
            })
    }

    // ---- left ----

    fn left_panel(&self, cx: &mut Ctx) -> AnyElement {
        let page = match self.left {
            Left::Model => self.model_tree(cx).into_any_element(),
            Left::Files => self.file_list(cx).into_any_element(),
            Left::Runs => self.run_list(cx).into_any_element(),
        };
        let pages = [Left::Model, Left::Files, Left::Runs];
        column()
            .size_full()
            .child(
                TabBar::new("left")
                    .underline()
                    .px_3()
                    .small()
                    .selected_index(pages.iter().position(|p| *p == self.left).unwrap_or(0))
                    .children(["Model", "Files", "Runs"].map(|n| Tab::new().label(n)))
                    .on_click(cx.listener(move |w, k: &usize, _, cx| {
                        w.left = pages[*k];
                        cx.notify();
                    })),
            )
            .child(page)
            .into_any_element()
    }

    fn model_tree(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let nodes = self.nodes(cx);
        let n = nodes.len();
        let nodes = std::rc::Rc::new(nodes);
        let me = cx.entity();
        column()
            .flex_1()
            .min_h_0()
            .child(
                row()
                    .gap_1()
                    .p_2()
                    .child(Input::new(&self.tree_filter).small().cleanable(true))
                    .child(
                        icon_button("add", IconName::Plus, "Add to the selected block")
                            .disabled(self.file.is_none())
                            .on_click(cx.listener(|w, _, win, cx| w.add(win, cx))),
                    )
                    .child(
                        icon_button("add-top", IconName::ListPlus, "Add a top-level block")
                            .disabled(self.file.is_none())
                            .on_click(cx.listener(|w, _, win, cx| {
                                w.ask_for(Purpose::Add(String::new()), win, cx);
                            })),
                    ),
            )
            .child(
                uniform_list("model-tree", n, move |range, _, cx| {
                    range
                        .map(|k| tree_row(&me, &nodes[k], cx))
                        .collect::<Vec<_>>()
                })
                .flex_1(),
            )
    }

    fn file_list(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let theme = cx.theme();
        let (hover, muted, here) = (
            theme.list_hover,
            theme.muted_foreground,
            self.folder.clone(),
        );
        let shown = |n: &str| {
            [".i", ".e", ".exo", ".csv"].iter().any(|x| n.ends_with(x)) || n.contains(".e-s")
        };
        let mut items: Vec<AnyElement> = Vec::new();
        if !here.is_empty() {
            let up = here.rsplit_once('/').map_or("", |x| x.0).to_string();
            items.push(
                row()
                    .id("file-up")
                    .role(Role::Button)
                    .aria_label("Folder above")
                    .test_support()
                    .px_3()
                    .py_1()
                    .gap_2()
                    .hover(|s| s.bg(hover))
                    .child(Icon::new(IconName::CornerLeftUp).small())
                    .child(here.clone())
                    .on_click(cx.listener(move |w, _, win, cx| w.list(up.clone(), win, cx)))
                    .into_any_element(),
            );
        }
        for e in self
            .entries
            .iter()
            .filter(|e| e.is_folder || shown(&e.name))
        {
            let path = if here.is_empty() {
                e.name.clone()
            } else {
                format!("{here}/{}", e.name)
            };
            let open = self.file.as_deref() == Some(&path);
            let icon = match e.name.rsplit('.').next() {
                _ if e.is_folder => IconName::Folder,
                Some("i") => IconName::FileText,
                Some("csv") => IconName::ChartLine,
                _ => IconName::Box,
            };
            let folder = e.is_folder;
            let size = if folder {
                String::new()
            } else {
                size_text(e.size)
            };
            items.push(
                row()
                    .id(SharedString::from(format!("file:{path}")))
                    .role(Role::Button)
                    .aria_label(e.name.clone())
                    .test_support()
                    .px_3()
                    .py_1()
                    .gap_2()
                    .when(open, |d| d.bg(cx.theme().list_active))
                    .hover(|s| s.bg(hover))
                    .child(Icon::new(icon).small().text_color(muted))
                    .child(div().flex_1().truncate().child(e.name.clone()))
                    .child(div().text_xs().text_color(muted).child(size))
                    .on_click(cx.listener(move |w, _, win, cx| {
                        if folder {
                            w.list(path.clone(), win, cx);
                        } else {
                            w.open(path.clone(), win, cx);
                        }
                    }))
                    .into_any_element(),
            );
        }
        let empty = items.is_empty();
        column()
            .flex_1()
            .min_h_0()
            .text_sm()
            .child(
                row().p_2().child(
                    Button::new("new-input")
                        .small()
                        .outline()
                        .icon(IconName::Plus)
                        .label("New input")
                        .on_click(
                            cx.listener(|w, _, win, cx| w.ask_for(Purpose::NewFile, win, cx)),
                        ),
                ),
            )
            .child(
                column()
                    .flex_1()
                    .min_h_0()
                    .overflow_y_scrollbar()
                    .children(items)
                    .when(empty, |d| {
                        d.child(
                            div()
                                .p_3()
                                .text_color(muted)
                                .child("No inputs or results in this folder"),
                        )
                    }),
            )
    }

    fn run_list(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let hover = cx.theme().list_hover;
        let muted = cx.theme().muted_foreground;
        let items: Vec<_> = (self.runs.iter())
            .map(|r| {
                let id = r.id;
                let name = r.file.rsplit('/').next().unwrap_or(&r.file).to_string();
                let detail = format!(
                    "run {id} · {} · {:.1} s · step {}",
                    r.state.name(),
                    r.seconds,
                    r.progress.step()
                );
                row()
                    .id(("run", id))
                    .role(Role::Button)
                    .aria_label(name.clone())
                    .test_support()
                    .px_3()
                    .py_1()
                    .gap_2()
                    .when(self.run == Some(id), |d| d.bg(cx.theme().list_active))
                    .hover(|s| s.bg(hover))
                    .child(
                        Icon::new(state_icon(r.state))
                            .small()
                            .text_color(state_colour(r.state, cx)),
                    )
                    .child(
                        column()
                            .min_w_0()
                            .child(div().truncate().child(name))
                            .child(div().text_xs().text_color(muted).child(detail)),
                    )
                    .on_click(cx.listener(move |w, _, win, cx| w.show_run(id, win, cx)))
            })
            .collect();
        let empty = items.is_empty();
        column()
            .flex_1()
            .min_h_0()
            .text_sm()
            .child(
                column()
                    .flex_1()
                    .min_h_0()
                    .overflow_y_scrollbar()
                    .children(items)
                    .when(empty, |d| {
                        d.child(div().p_3().text_color(muted).child("Nothing has run yet"))
                    }),
            )
            .child(
                row()
                    .p_2()
                    .gap_2()
                    .border_t_1()
                    .border_color(cx.theme().border)
                    .child("Threads")
                    .children([0usize, 1, 2, 4].map(|n| {
                        Button::new(("threads", n))
                            .xsmall()
                            .ghost()
                            .selected(self.options.threads == n)
                            .label(if n == 0 {
                                "auto".to_string()
                            } else {
                                n.to_string()
                            })
                            .on_click(cx.listener(move |w, _, _, cx| {
                                w.options.threads = n;
                                cx.notify();
                            }))
                    })),
            )
    }

    // ---- middle ----

    fn middle_panel(&self, cx: &mut Ctx) -> AnyElement {
        let page = match self.middle {
            Middle::Settings => self.settings(cx).into_any_element(),
            Middle::Text => div()
                .flex_1()
                .min_h_0()
                .child(Editor::new(&self.editor).h(relative(1.)).appearance(false))
                .into_any_element(),
            Middle::Form => self.form_page(cx).into_any_element(),
        };
        let pages = [Middle::Settings, Middle::Text, Middle::Form];
        column()
            .size_full()
            .child(
                TabBar::new("middle")
                    .underline()
                    .px_3()
                    .small()
                    .selected_index(pages.iter().position(|p| *p == self.middle).unwrap_or(0))
                    .children(["Settings", "Text", "Form"].map(|n| Tab::new().label(n)))
                    .on_click(cx.listener(move |w, k: &usize, win, cx| {
                        w.middle = pages[*k];
                        if w.middle == Middle::Text {
                            w.show_line(win, cx);
                        }
                        cx.notify();
                    })),
            )
            .child(page)
            .into_any_element()
    }

    fn settings(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let theme = cx.theme();
        let (muted, danger) = (theme.muted_foreground, theme.danger);
        if let Some(e) = self.doc.error() {
            return column()
                .p_4()
                .gap_2()
                .child(
                    div()
                        .text_color(danger)
                        .child(format!("Line {}: {}", e.line, e.message)),
                )
                .child(
                    div()
                        .text_sm()
                        .text_color(muted)
                        .child("The settings return as soon as the text can be read again."),
                )
                .child(
                    Button::new("to-text")
                        .small()
                        .label("Open the text")
                        .on_click(cx.listener(|w, _, _, cx| {
                            w.middle = Middle::Text;
                            cx.notify();
                        })),
                )
                .into_any_element();
        }
        if self.selected.is_empty() {
            return div()
                .p_4()
                .text_sm()
                .text_color(muted)
                .child("Open an input from Files, or make a new one, and select a block.")
                .into_any_element();
        }
        let block = self.selected.clone();
        let class = self.doc.class(&block);
        let known = class.as_ref().and_then(|c| self.syntax.classes.get(c));
        let typed = class.is_some() || !self.syntax.choices(&block, "").is_empty();
        let active = self.doc.is_active(&block);
        let total = self.syntax.params_of(&block, class.as_deref()).len();
        let mut list: Vec<AnyElement> = Vec::new();
        let mut group = String::new();
        for (k, r) in self.rows.iter().enumerate() {
            let g = r.param.as_ref().map_or("", |p| p.group.as_str());
            if g != group {
                group = g.to_string();
                list.push(
                    div()
                        .pt_3()
                        .pb_1()
                        .text_xs()
                        .font_weight(FontWeight::SEMIBOLD)
                        .text_color(muted)
                        .child(group.clone())
                        .into_any_element(),
                );
            }
            list.push(self.param_row(k, r, class.as_deref(), cx));
        }
        let of_block = block.clone();
        column()
            .flex_1()
            .min_h_0()
            .child(
                column()
                    .p_3()
                    .gap_1()
                    .border_b_1()
                    .border_color(cx.theme().border)
                    .child(
                        row()
                            .gap_1()
                            .child(
                                div()
                                    .flex_1()
                                    .truncate()
                                    .font_weight(FontWeight::SEMIBOLD)
                                    .child(block.clone()),
                            )
                            .child(
                                icon_button("block-active", IconName::Power, "Switch on or off")
                                    .selected(active)
                                    .on_click(
                                        cx.listener(|w, _, win, cx| w.toggle_active(win, cx)),
                                    ),
                            )
                            .child(
                                icon_button("block-up", IconName::ArrowUp, "Move up")
                                    .on_click(cx.listener(|w, _, win, cx| w.shift(false, win, cx))),
                            )
                            .child(
                                icon_button("block-down", IconName::ArrowDown, "Move down")
                                    .on_click(cx.listener(|w, _, win, cx| w.shift(true, win, cx))),
                            )
                            .child(
                                icon_button("block-rename", IconName::Pencil, "Rename everywhere")
                                    .on_click(cx.listener(|w, _, win, cx| w.rename(win, cx))),
                            )
                            .child(
                                icon_button("block-copy", IconName::Copy, "Duplicate")
                                    .on_click(cx.listener(|w, _, win, cx| w.duplicate(win, cx))),
                            )
                            .child(
                                icon_button("block-remove", IconName::Trash, "Remove")
                                    .on_click(cx.listener(|w, _, win, cx| w.remove(win, cx))),
                            ),
                    )
                    .when(typed, |d| {
                        d.child(
                            row()
                                .gap_2()
                                .text_sm()
                                .child("Type")
                                .child(
                                    Button::new("block-type")
                                        .small()
                                        .outline()
                                        .label(class.clone().unwrap_or_else(|| "choose".into()))
                                        .icon(IconName::ChevronsUpDown)
                                        .on_click(cx.listener(move |w, _, win, cx| {
                                            w.ask_for(Purpose::SetType(of_block.clone()), win, cx);
                                        })),
                                )
                                .when(known.is_some_and(|c| c.absent), |d| {
                                    d.child(
                                        div()
                                            .text_xs()
                                            .text_color(danger)
                                            .child("not in this solver"),
                                    )
                                }),
                        )
                    })
                    .children(known.filter(|c| !c.doc.is_empty()).map(|c| {
                        div()
                            .text_xs()
                            .text_color(muted)
                            .line_clamp(4)
                            .child(c.doc.clone())
                    })),
            )
            .child(
                row()
                    .p_2()
                    .gap_2()
                    .child(Input::new(&self.param_filter).small().cleanable(true))
                    .child(
                        Button::new("show-all")
                            .small()
                            .ghost()
                            .selected(self.show_all)
                            .label(format!("All {total}"))
                            .tooltip("Also parameters that have their default")
                            .on_click(cx.listener(|w, _, win, cx| {
                                w.show_all = !w.show_all;
                                w.make_rows(win, cx);
                            })),
                    ),
            )
            .child(
                column()
                    .flex_1()
                    .min_h_0()
                    .overflow_y_scrollbar()
                    .px_3()
                    .pb_4()
                    .children(list),
            )
            .into_any_element()
    }

    fn param_row(&self, k: usize, r: &Row, class: Option<&str>, cx: &mut Ctx) -> AnyElement {
        let theme = cx.theme();
        let (muted, danger, warning) = (theme.muted_foreground, theme.danger, theme.warning);
        let name = r.path[self.selected.len()..]
            .trim_start_matches('/')
            .to_string();
        let set = self.doc.outline().field(&r.path).is_some();
        let required = r.param.as_ref().is_some_and(|p| p.required);
        let refused = self.syntax.is_refused(class, &name);
        let finding = self.findings.iter().find(|f| f.path == r.path);
        let wrong = r
            .error
            .clone()
            .or_else(|| finding.map(|f| f.message.clone()));
        let doc = r.param.as_ref().map_or_else(
            || "The syntax does not know this parameter".to_string(),
            |p| p.doc.clone(),
        );
        let in_form = self.form.entries.iter().any(|e| e.path == r.path);
        let (path, starred, varied) = (r.path.clone(), r.path.clone(), r.path.clone());
        let numeric = (r.param.as_ref()).is_some_and(|p| matches!(p.kind, Kind::Real | Kind::Int));
        column()
            .id(SharedString::from(format!("param:{}", r.path)))
            .py_1p5()
            .gap_0p5()
            .child(
                row()
                    .gap_1()
                    .text_sm()
                    .child(
                        div()
                            .when(set || required, |d| d.font_weight(FontWeight::MEDIUM))
                            .when(!set && !required, |d| d.text_color(muted))
                            .child(name),
                    )
                    .when(required, |d| d.child(div().text_color(danger).child("*")))
                    .when(refused, |d| {
                        d.child(
                            div()
                                .text_xs()
                                .text_color(warning)
                                .child("not in this solver"),
                        )
                    })
                    .child(div().flex_1())
                    .when(numeric && set, |d| {
                        d.child(
                            Button::new(("vary", k))
                                .xsmall()
                                .ghost()
                                .icon(IconName::FlaskConical)
                                .tooltip("Vary it in a study")
                                .on_click(cx.listener(move |w, _, win, cx| {
                                    w.add_sweep(varied.clone(), win, cx);
                                })),
                        )
                    })
                    .child(
                        Button::new(("star", k))
                            .xsmall()
                            .ghost()
                            .icon(IconName::Star)
                            .selected(in_form)
                            .tooltip("Show it in the form")
                            .on_click(cx.listener(move |w, _, _, cx| {
                                w.form.toggle(&starred);
                                cx.notify();
                            })),
                    )
                    .when(set, |d| {
                        d.child(
                            Button::new(("clear", k))
                                .xsmall()
                                .ghost()
                                .icon(IconName::RotateCcw)
                                .tooltip("Take it out of the input: the default holds")
                                .on_click(cx.listener(move |w, _, win, cx| {
                                    w.set(&path, "", win, cx);
                                })),
                        )
                    }),
            )
            .child(self.value_field(k, r, wrong.is_some(), cx))
            .children(wrong.map(|w| div().text_xs().text_color(danger).child(w)))
            .when(!doc.is_empty(), |d| {
                d.child(div().text_xs().text_color(muted).line_clamp(2).child(doc))
            })
            .into_any_element()
    }

    /// The field for a value: a switch, or text with the possible values beside it.
    fn value_field(&self, k: usize, r: &Row, wrong: bool, cx: &mut Ctx) -> AnyElement {
        let is_switch = |p: &Param| p.kind == Kind::Bool && !p.array;
        if let Some(p) = r.param.as_ref().filter(|p| is_switch(p)) {
            let now = self.doc.value(&r.path).or(p.default.clone());
            let on = matches!(now.as_deref(), Some("true" | "TRUE" | "1" | "on" | "yes"));
            let path = r.path.clone();
            return Checkbox::new(("switch", k))
                .label(if on { "true" } else { "false" })
                .checked(on)
                .on_change(cx.listener(move |w, on: &bool, win, cx| {
                    w.set(&path, if *on { "true" } else { "false" }, win, cx);
                }))
                .into_any_element();
        }
        let all = r
            .param
            .as_ref()
            .map_or(Vec::new(), |p| check::choices(&self.doc, p));
        let array = r.param.as_ref().is_some_and(|p| p.array);
        let (me, path, now) = (cx.entity(), r.path.clone(), self.doc.value(&r.path));
        row()
            .gap_1()
            .child(
                Input::new(&r.input)
                    .small()
                    .flex_1()
                    .when(wrong, |i| i.border_color(cx.theme().danger)),
            )
            .when(!all.is_empty(), |d| {
                d.child(
                    Button::new(("choices", k))
                        .small()
                        .ghost()
                        .icon(IconName::ChevronDown)
                        .tooltip("Possible values")
                        .dropdown_menu(move |menu, _, _| {
                            let menu = menu.scrollable(true).max_h(px(360.));
                            all.iter().fold(menu, |menu, c| {
                                let (me, path, c) = (me.clone(), path.clone(), c.clone());
                                let old = now.clone().unwrap_or_default();
                                let parts: Vec<&str> = old.split_whitespace().collect();
                                let has = parts.contains(&c.as_str());
                                // lists gather the values that are chosen
                                let new = if !array {
                                    c.clone()
                                } else if has {
                                    let rest = parts.iter().filter(|p| **p != c);
                                    rest.copied().collect::<Vec<_>>().join(" ")
                                } else {
                                    format!("{old} {c}").trim().to_string()
                                };
                                let item = PopupMenuItem::new(c).checked(has);
                                menu.item(item.on_click(move |_, win, cx| {
                                    me.update(cx, |w, cx| w.set(&path, &new, win, cx));
                                }))
                            })
                        }),
                )
            })
            .into_any_element()
    }

    /// The simplified form: chosen parameters with names, units and limits.
    fn form_page(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let theme = cx.theme();
        let (muted, danger) = (theme.muted_foreground, theme.danger);
        let entries: Vec<_> = (self.form.entries.iter().enumerate())
            .map(|(k, e)| {
                let value = self.doc.value(&e.path);
                let (path, off) = (e.path.clone(), e.path.clone());
                let steps = value.as_ref().and_then(|v| v.parse::<f64>().ok()).is_some();
                let wrong = match &value {
                    Some(v) => e.check(v),
                    None => Some("this parameter is not in the input".into()),
                };
                let step = |id: &'static str, icon, by: f64| {
                    let path = path.clone();
                    Button::new((id, k))
                        .small()
                        .ghost()
                        .icon(icon)
                        .on_click(cx.listener(move |w, _, win, cx| w.nudge(&path, by, win, cx)))
                };
                column()
                    .gap_1()
                    .py_2()
                    .child(
                        row()
                            .gap_2()
                            .child(
                                div()
                                    .flex_1()
                                    .font_weight(FontWeight::MEDIUM)
                                    .child(e.label.clone()),
                            )
                            .child(
                                Button::new(("form-off", k))
                                    .xsmall()
                                    .ghost()
                                    .icon(IconName::X)
                                    .tooltip("Take it out of the form")
                                    .on_click(cx.listener(move |w, _, _, cx| {
                                        w.form.toggle(&off);
                                        cx.notify();
                                    })),
                            ),
                    )
                    .child(
                        row()
                            .gap_2()
                            .child(div().text_xl().child(value.unwrap_or_else(|| "—".into())))
                            .child(div().text_color(muted).child(e.unit.clone()))
                            .child(div().flex_1())
                            .when(steps, |d| {
                                d.child(step("less", IconName::Minus, -1.)).child(step(
                                    "more",
                                    IconName::Plus,
                                    1.,
                                ))
                            }),
                    )
                    .child(
                        div()
                            .text_xs()
                            .text_color(muted)
                            .child(if e.help.is_empty() {
                                e.path.clone()
                            } else {
                                e.help.clone()
                            }),
                    )
                    .children(wrong.map(|w| div().text_xs().text_color(danger).child(w)))
            })
            .collect();
        let results = self.last_results().into_iter().map(|(n, v)| {
            row()
                .justify_between()
                .py_1()
                .child(n)
                .child(div().font_weight(FontWeight::SEMIBOLD).child(label(v)))
        });
        let results: Vec<_> = results.collect();
        column()
            .flex_1()
            .min_h_0()
            .overflow_y_scrollbar()
            .p_3()
            .child(
                row()
                    .child(div().flex_1().text_lg().child(if self.form.title.is_empty() {
                        "Form".to_string()
                    } else {
                        self.form.title.clone()
                    }))
                    .child(
                        Button::new("app-mode")
                            .small()
                            .outline()
                            .label(if self.app_mode { "Edit the model" } else { "App view" })
                            .on_click(cx.listener(|w, _, _, cx| w.toggle_app(cx))),
                    ),
            )
            .child(div().text_sm().text_color(muted).child(if entries.is_empty() {
                "Mark parameters with the star in Settings. They appear here as a small app that \
                 others can use without knowing the model."
                    .to_string()
            } else {
                self.form.description.clone()
            }))
            .children(entries)
            .when(!results.is_empty(), |d| {
                d.child(
                    div().pt_4().text_sm().text_color(muted).child("Results of the last step"),
                )
                .children(results)
            })
    }

    /// Changes a number of the form by a tenth, within its limits.
    fn nudge(&mut self, path: &str, by: f64, window: &mut Window, cx: &mut Ctx) {
        let Some(v) = self.doc.value(path).and_then(|v| v.parse::<f64>().ok()) else {
            return;
        };
        let whole = v.fract() == 0. && self.param(path).is_some_and(|p| p.kind == Kind::Int);
        let new = match v {
            _ if whole => v + by * (v.abs() * 0.1).round().max(1.),
            0. => by * 0.1,
            v => v + by * v.abs() * 0.1,
        };
        // ten digits hide the rounding of the arithmetic
        let text = format!("{new:.10e}")
            .parse::<f64>()
            .unwrap_or(new)
            .to_string();
        let done = self.form.apply(&mut self.doc, path, &text);
        match done {
            Ok(()) => self.changed(true, window, cx),
            Err(e) => self.problem(&e, window, cx),
        }
    }

    fn last_results(&self) -> Vec<(String, f64)> {
        let Some(run) = self.shown_run() else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for t in run.files.iter().filter_map(|f| self.tables.get(f)) {
            for (n, c) in t.names.iter().zip(&t.columns) {
                if n != "time"
                    && let Some(v) = c.last()
                {
                    out.push((n.clone(), *v));
                }
            }
        }
        out.truncate(20);
        out
    }

    // ---- main ----

    fn main_panel(&self, cx: &mut Ctx) -> AnyElement {
        let page = match self.main {
            Main::Graphics => self.stage.clone().into_any_element(),
            Main::Curves => self.curves_page(cx).into_any_element(),
            Main::Study => self.study_page(cx).into_any_element(),
            Main::Versions => self.versions_page(cx).into_any_element(),
        };
        let pages = [Main::Graphics, Main::Curves, Main::Study, Main::Versions];
        column()
            .size_full()
            .child(
                TabBar::new("main")
                    .underline()
                    .px_3()
                    .small()
                    .selected_index(pages.iter().position(|p| *p == self.main).unwrap_or(0))
                    .children(
                        ["Graphics", "Curves", "Study", "Versions"].map(|n| Tab::new().label(n)),
                    )
                    .on_click(cx.listener(move |w, k: &usize, _, cx| {
                        w.main = pages[*k];
                        cx.notify();
                    })),
            )
            .child(div().flex_1().min_h_0().child(page))
            .into_any_element()
    }

    fn curves_page(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let muted = cx.theme().muted_foreground;
        let me = cx.entity();
        let mut names: Vec<String> = Vec::new();
        for t in self.tables.values() {
            for n in &t.names {
                if !names.contains(n) {
                    names.push(n.clone());
                }
            }
        }
        let x = self.x_axis.clone();
        let axis = Button::new("x-axis")
            .small()
            .ghost()
            .dropdown_caret(true)
            .label(format!("x: {}", x.as_deref().unwrap_or("automatic")))
            .dropdown_menu(move |menu, _, _| {
                let all = std::iter::once(None).chain(names.iter().cloned().map(Some));
                all.fold(menu.scrollable(true).max_h(px(400.)), |menu, n| {
                    let me = me.clone();
                    let text = n.clone().unwrap_or_else(|| "Automatic".into());
                    let item = PopupMenuItem::new(text).checked(n == x);
                    menu.item(item.on_click(move |_, _, cx| {
                        me.update(cx, |w, cx| {
                            w.x_axis = n.clone();
                            w.plot(cx);
                        });
                    }))
                })
            });
        let mut list: Vec<AnyElement> = Vec::new();
        for (f, (file, t)) in self.tables.iter().enumerate() {
            list.push(
                div()
                    .pt_2()
                    .text_xs()
                    .text_color(muted)
                    .truncate()
                    .child(file.clone())
                    .into_any_element(),
            );
            for (c, n) in t.names.iter().enumerate() {
                let key = (file.clone(), n.clone());
                list.push(
                    Checkbox::new(("curve", f * 10_000 + c))
                        .label(n.clone())
                        .checked(self.plotted.contains(&key))
                        .on_change(cx.listener(move |w, on: &bool, _, cx| {
                            if *on {
                                w.plotted.insert(key.clone());
                            } else {
                                w.plotted.remove(&key);
                            }
                            w.plot(cx);
                        }))
                        .into_any_element(),
                );
            }
        }
        row()
            .size_full()
            .items_start()
            .child(
                column()
                    .w(px(210.))
                    .h_full()
                    .p_2()
                    .gap_1()
                    .text_sm()
                    .border_r_1()
                    .border_color(cx.theme().border)
                    .child(axis)
                    .child(
                        Checkbox::new("log-y")
                            .label("Logarithmic")
                            .checked(self.log_y)
                            .on_change(cx.listener(|w, on: &bool, _, cx| {
                                w.log_y = *on;
                                w.plot(cx);
                            })),
                    )
                    .when(self.line.is_some(), |d| {
                        d.child(
                            Button::new("no-line")
                                .xsmall()
                                .icon(IconName::X)
                                .label("Close the line plot")
                                .on_click(cx.listener(|w, _, _, cx| {
                                    w.line = None;
                                    w.plot(cx);
                                })),
                        )
                    })
                    .when(self.history.is_some(), |d| {
                        d.child(
                            Button::new("no-history")
                                .xsmall()
                                .ghost()
                                .icon(IconName::X)
                                .label("Picked history")
                                .on_click(cx.listener(|w, _, _, cx| {
                                    w.history = None;
                                    w.plot(cx);
                                })),
                        )
                    })
                    .child(
                        column()
                            .flex_1()
                            .min_h_0()
                            .overflow_y_scrollbar()
                            .gap_1()
                            .children(list),
                    ),
            )
            .child(div().flex_1().h_full().min_w_0().child(self.curves.clone()))
    }

    fn study_page(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let theme = cx.theme();
        let (muted, danger, border) = (theme.muted_foreground, theme.danger, theme.border);
        let study = self.study(cx);
        let cases = study.and_then(|s| {
            if s.sweeps.is_empty() {
                Ok(0)
            } else {
                s.cases().map(|c| c.len())
            }
        });
        let sweeps = self.sweeps.iter().enumerate().map(|(k, s)| {
            row()
                .gap_2()
                .child(div().w(px(220.)).truncate().child(s.path.clone()))
                .child(Input::new(&s.input).small().flex_1())
                .child(
                    icon_button(("sweep-off", k), IconName::X, "Do not vary it").on_click(
                        cx.listener(move |w, _, _, cx| {
                            w.sweeps.remove(k);
                            cx.notify();
                        }),
                    ),
                )
        });
        let sweeps: Vec<_> = sweeps.collect();
        let n = *cases.as_ref().unwrap_or(&0);
        let table = self.studies.last().map(|s| {
            let head: Vec<String> = (s.study.sweeps.iter().map(|w| leaf(&w.path).to_string()))
                .chain(["state".into()])
                .chain(
                    s.cases
                        .iter()
                        .find(|c| !c.results.is_empty())
                        .into_iter()
                        .flat_map(|c| c.results.iter().map(|r| r.0.clone())),
                )
                .collect();
            let cell = |t: String| div().w(px(120.)).px_2().py_0p5().truncate().child(t);
            let lines = s.cases.iter().enumerate().map(|(k, c)| {
                let run = c.run;
                row()
                    .id(("case", k))
                    .role(Role::Button)
                    .aria_label(c.values.join(", "))
                    .test_support()
                    .hover(|d| d.bg(cx.theme().list_hover))
                    .children(c.values.iter().cloned().map(cell))
                    .child(cell(c.state.name().into()).text_color(state_colour(c.state, cx)))
                    .children(c.results.iter().map(|r| cell(label(r.1))))
                    .on_click(cx.listener(move |w, _, win, cx| w.show_run(run, win, cx)))
            });
            column()
                .text_sm()
                .child(
                    row()
                        .border_b_1()
                        .border_color(border)
                        .text_color(muted)
                        .children(head.into_iter().map(cell)),
                )
                .children(lines)
        });
        column()
            .size_full()
            .child(
                column()
                    .p_3()
                    .gap_2()
                    .text_sm()
                    .border_b_1()
                    .border_color(border)
                    .when(sweeps.is_empty(), |d| {
                        d.child(div().text_color(muted).child(
                            "Vary parameters of the input and see how the postprocessors follow.",
                        ))
                    })
                    .children(sweeps)
                    .child(
                        row()
                            .gap_2()
                            .child(
                                Button::new("add-sweep")
                                    .small()
                                    .outline()
                                    .icon(IconName::Plus)
                                    .label("Parameter")
                                    .disabled(self.file.is_none())
                                    .on_click(cx.listener(|w, _, win, cx| {
                                        w.ask_for(Purpose::Sweep, win, cx);
                                    })),
                            )
                            .when(self.sweeps.len() > 1, |d| {
                                d.child(
                                    Checkbox::new("together")
                                        .label("Vary together, not all combinations")
                                        .checked(self.together)
                                        .on_change(cx.listener(|w, on: &bool, _, cx| {
                                            w.together = *on;
                                            cx.notify();
                                        })),
                                )
                            })
                            .child(div().flex_1())
                            .child(match &cases {
                                Ok(n) => div().text_color(muted).child(match n {
                                    1 => "1 run".to_string(),
                                    n => format!("{n} runs"),
                                }),
                                Err(e) => div().text_color(danger).child(e.clone()),
                            })
                            .child(
                                Button::new("run-study")
                                    .small()
                                    .primary()
                                    .icon(IconName::Play)
                                    .label("Run the study")
                                    .disabled(n == 0)
                                    .on_click(cx.listener(|w, _, win, cx| w.start_study(win, cx))),
                            ),
                    ),
            )
            .child(
                div()
                    .h(relative(0.4))
                    .min_h_0()
                    .overflow_y_scrollbar()
                    .children(table),
            )
            .child(div().flex_1().min_h_0().child(self.study_chart.clone()))
    }

    fn versions_page(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let theme = cx.theme();
        let (muted, border, hover) = (theme.muted_foreground, theme.border, theme.list_hover);
        let colours = (theme.success, theme.danger, theme.warning);
        let now = self.compared.as_ref().map(|c| c.0);
        let list = self.versions.iter().map(|v| {
            let number = v.number;
            column()
                .id(("version", number))
                .role(Role::Button)
                .aria_label(format!("Version {number}"))
                .test_support()
                .px_3()
                .py_1()
                .when(now == Some(number), |d| d.bg(cx.theme().list_active))
                .hover(|d| d.bg(hover))
                .child(if v.note.is_empty() {
                    format!("Version {number}")
                } else {
                    v.note.clone()
                })
                .child(
                    div()
                        .text_xs()
                        .text_color(muted)
                        .child(format!("{number} · {}", date(v.saved))),
                )
                .on_click(cx.listener(move |w, _, win, cx| w.compare_version(number, win, cx)))
        });
        let list: Vec<_> = list.collect();
        let differences = self.compared.as_ref().map(|(number, _, d)| {
            let lines = d.iter().enumerate().map(|(k, x)| {
                let (sign, colour) = match x.change {
                    Change::Added => ("+", colours.0),
                    Change::Removed => ("−", colours.1),
                    Change::Changed => ("~", colours.2),
                };
                let what = match x.change {
                    _ if x.is_block => String::new(),
                    Change::Added => x.after.clone(),
                    Change::Removed => x.before.clone(),
                    Change::Changed => format!("{} → {}", x.before, x.after),
                };
                let block = if x.is_block {
                    x.path.clone()
                } else {
                    mrs_gui_core::document::parent(&x.path).into()
                };
                row()
                    .id(("difference", k))
                    .gap_3()
                    .px_3()
                    .py_0p5()
                    .hover(|d| d.bg(hover))
                    .child(div().w(px(10.)).text_color(colour).child(sign))
                    .child(div().w(px(260.)).truncate().child(x.path.clone()))
                    .child(div().flex_1().truncate().text_color(muted).child(what))
                    .on_click(cx.listener(move |w, _, win, cx| w.select(block.clone(), win, cx)))
            });
            let head = match d.len() {
                0 => format!("Version {number} means the same as the present input"),
                n => format!("{n} differences since version {number}"),
            };
            column()
                .gap_1()
                .child(
                    row().p_3().child(div().flex_1().child(head)).child(
                        Button::new("restore")
                            .small()
                            .outline()
                            .icon(IconName::RotateCcw)
                            .label("Bring it back")
                            .on_click(cx.listener(|w, _, win, cx| w.restore_version(win, cx))),
                    ),
                )
                .children(lines)
        });
        let runs = self.run_difference.as_ref().map(|(title, d)| {
            column()
                .p_3()
                .gap_1()
                .border_t_1()
                .border_color(border)
                .child(format!("Largest differences of {title}"))
                .children(d.iter().map(|(n, v)| {
                    row()
                        .gap_3()
                        .child(div().w(px(260.)).truncate().child(n.clone()))
                        .child(label(*v))
                }))
        });
        row()
            .size_full()
            .items_start()
            .text_sm()
            .child(
                column()
                    .w(px(230.))
                    .h_full()
                    .border_r_1()
                    .border_color(border)
                    .child(
                        div().p_2().child(
                            Button::new("keep-version")
                                .small()
                                .outline()
                                .icon(IconName::Plus)
                                .label("Keep a version")
                                .disabled(self.file.is_none())
                                .on_click(cx.listener(|w, _, win, cx| {
                                    w.ask_for(Purpose::Note, win, cx);
                                })),
                        ),
                    )
                    .child(
                        column()
                            .flex_1()
                            .min_h_0()
                            .overflow_y_scrollbar()
                            .children(list),
                    ),
            )
            .child(
                column()
                    .flex_1()
                    .h_full()
                    .min_w_0()
                    .overflow_y_scrollbar()
                    .when(differences.is_none() && runs.is_none(), |d| {
                        d.child(div().p_3().text_color(muted).child(
                            "Choose a version to see what changed in meaning, not in spelling.",
                        ))
                    })
                    .children(differences)
                    .children(runs),
            )
    }

    // ---- bottom ----

    fn bottom_panel(&self, cx: &mut Ctx) -> AnyElement {
        let page = match self.bottom {
            Bottom::Messages => self.messages(cx).into_any_element(),
            Bottom::Log => self.log_page(cx).into_any_element(),
            Bottom::Convergence => self.convergence.clone().into_any_element(),
        };
        let pages = [Bottom::Messages, Bottom::Log, Bottom::Convergence];
        let n = self.findings.len();
        let first = if n > 0 {
            format!("Messages ({n})")
        } else {
            "Messages".into()
        };
        let names = [first, "Log".to_string(), "Convergence".to_string()];
        column()
            .size_full()
            .child(
                TabBar::new("bottom")
                    .underline()
                    .px_3()
                    .small()
                    .selected_index(pages.iter().position(|p| *p == self.bottom).unwrap_or(0))
                    .children(names.map(|n| Tab::new().label(n)))
                    .on_click(cx.listener(move |w, k: &usize, _, cx| {
                        w.bottom = pages[*k];
                        cx.notify();
                    })),
            )
            .child(div().flex_1().min_h_0().child(page))
            .into_any_element()
    }

    fn messages(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let theme = cx.theme();
        let (muted, danger, warning, success, hover) = (
            theme.muted_foreground,
            theme.danger,
            theme.warning,
            theme.success,
            theme.list_hover,
        );
        let findings = self.findings.iter().enumerate().map(|(k, f)| {
            let (icon, colour) = match f.level {
                Level::Error => (IconName::CircleX, danger),
                _ => (IconName::TriangleAlert, warning),
            };
            row()
                .id(("finding", k))
                .role(Role::Button)
                .aria_label(f.message.clone())
                .test_support()
                .px_3()
                .py_1()
                .gap_2()
                .hover(|d| d.bg(hover))
                .child(Icon::new(icon).small().text_color(colour))
                .child(
                    div()
                        .w(px(56.))
                        .text_color(muted)
                        .child(format!("line {}", f.line)),
                )
                .child(div().flex_1().child(f.message.clone()))
                .children(f.proposal.clone().map(|p| {
                    Button::new(("repair", k))
                        .xsmall()
                        .outline()
                        .label(format!("Use {p}"))
                        .on_click(cx.listener(move |w, _, win, cx| {
                            cx.stop_propagation();
                            w.repair(k, win, cx);
                        }))
                }))
                .on_click(cx.listener(move |w, _, win, cx| w.go_to_finding(k, win, cx)))
        });
        let findings: Vec<_> = findings.collect();
        let failed = self.shown_run().and_then(|r| r.progress.error.clone());
        let clean = findings.is_empty() && self.file.is_some();
        let note = |colour: Hsla, text: String| {
            div()
                .px_3()
                .py_1()
                .text_color(colour)
                .font_family(cx.theme().mono_font_family.clone())
                .text_xs()
                .child(text)
        };
        column()
            .size_full()
            .overflow_y_scrollbar()
            .py_1()
            .text_sm()
            .children(failed.map(|e| note(danger, e)))
            .children(self.verdict.as_ref().map(|v| {
                if v.ok {
                    note(success, "The solver accepts this input.".into())
                } else {
                    note(danger, v.output.clone())
                }
            }))
            .children(findings)
            .when(clean && self.verdict.is_none(), |d| {
                d.child(
                    div()
                        .px_3()
                        .py_1()
                        .text_color(muted)
                        .child("No problems found. Check asks the solver itself."),
                )
            })
    }

    fn log_page(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let (danger, warning) = (cx.theme().danger, cx.theme().warning);
        uniform_list(
            "log",
            self.log.len(),
            cx.processor(
                move |w: &mut Workbench, range: std::ops::Range<usize>, _, _| {
                    range
                        .map(|k| {
                            let l = w.log[k].clone();
                            let bad = l.contains("ERROR")
                                || l.contains("NOT PORTED")
                                || l.contains("NOT Converge");
                            let warn = l.contains("Warning") || l.contains("WARNING");
                            div()
                                .px_3()
                                .whitespace_nowrap()
                                .when(bad, |d| d.text_color(danger))
                                .when(warn, |d| d.text_color(warning))
                                .child(if l.is_empty() {
                                    SharedString::from(" ")
                                } else {
                                    l
                                })
                        })
                        .collect::<Vec<_>>()
                },
            ),
        )
        .track_scroll(&self.log_scroll)
        .size_full()
        .text_xs()
        .font_family(cx.theme().mono_font_family.clone())
    }

    fn status_bar(&self, cx: &mut Ctx) -> impl IntoElement + use<> {
        let muted = cx.theme().muted_foreground;
        let errors = self
            .findings
            .iter()
            .filter(|f| f.level == Level::Error)
            .count();
        let warnings = self.findings.len() - errors;
        let run = self.running().or(self.shown_run()).map(|r| {
            let part = r.progress.fraction().filter(|_| !r.state.is_over());
            // a steady problem has no steps to count
            let steps = match (r.progress.step(), r.progress.expected) {
                (0, _) => String::new(),
                (k, None) => format!(" · step {k}"),
                (k, Some(n)) => format!(" · step {k} of {n}"),
            };
            row()
                .gap_2()
                .child(div().text_color(state_colour(r.state, cx)).child(format!(
                    "run {} {}{steps} · {:.1} s",
                    r.id,
                    r.state.name(),
                    r.seconds
                )))
                .children(part.map(|p| {
                    div()
                        .w(px(140.))
                        .child(Progress::new("run-progress").value((100. * p) as f32))
                }))
        });
        let solver = match &self.hello.problem {
            Some(p) => div().text_color(cx.theme().danger).child(p.clone()),
            None => div().text_color(muted).child(self.hello.version.clone()),
        };
        row()
            .h(px(26.))
            .px_3()
            .gap_4()
            .text_xs()
            .border_t_1()
            .border_color(cx.theme().border)
            .bg(cx.theme().title_bar)
            .child(
                row()
                    .id("status-findings")
                    .role(Role::Button)
                    .aria_label("Problems")
                    .test_support()
                    .gap_1()
                    .child(if errors + warnings == 0 {
                        "no problems".to_string()
                    } else {
                        format!("{errors} errors, {warnings} warnings")
                    })
                    .on_click(cx.listener(|w, _, _, cx| {
                        w.bottom = Bottom::Messages;
                        cx.notify();
                    })),
            )
            .children(run)
            .child(div().flex_1())
            .child(
                div()
                    .text_color(muted)
                    .truncate()
                    .child(self.hello.folder.clone()),
            )
            .child(solver)
    }

    // ---- overlay ----

    fn overlay_layer(&self, cx: &mut Ctx) -> Option<impl IntoElement + use<>> {
        let o = self.overlay.as_ref()?;
        let theme = cx.theme();
        let (muted, danger) = (theme.muted_foreground, theme.danger);
        let prompt = o.purpose.is_prompt();
        let n = o.picks.len();
        let list = uniform_list(
            "picks",
            n,
            cx.processor(|w: &mut Workbench, range: std::ops::Range<usize>, _, cx| {
                let theme = cx.theme();
                let (muted, active, hover) =
                    (theme.muted_foreground, theme.list_active, theme.list_hover);
                let Some(o) = &w.overlay else {
                    return Vec::new();
                };
                range
                    .filter_map(|k| Some((k, o.picks.get(k)?.clone())))
                    .map(|(k, p)| {
                        row()
                            .id(("pick", k))
                            .role(Role::Button)
                            .aria_label(p.title.clone())
                            .test_support()
                            .h(px(44.))
                            .w_full()
                            .px_4()
                            .gap_3()
                            .when(k == o.selected, |d| d.bg(active))
                            .hover(|d| d.bg(hover))
                            .child(
                                column()
                                    .flex_1()
                                    .min_w_0()
                                    .child(div().text_sm().truncate().child(p.title))
                                    .child(
                                        div()
                                            .text_xs()
                                            .text_color(muted)
                                            .truncate()
                                            .child(p.detail),
                                    ),
                            )
                            .child(
                                div()
                                    .flex_shrink_0()
                                    .text_xs()
                                    .text_color(muted)
                                    .child(p.note),
                            )
                            .on_click(cx.listener(move |w, _, win, cx| {
                                if let Some(o) = &mut w.overlay {
                                    o.selected = k;
                                }
                                w.confirm(win, cx);
                            }))
                            .into_any_element()
                    })
                    .collect::<Vec<_>>()
            }),
        )
        .track_scroll(&o.list)
        .h(px(44. * n.min(9) as f32));
        Some(
            div()
                .id("overlay")
                .absolute()
                .inset_0()
                .occlude()
                .flex()
                .justify_center()
                .pt(px(90.))
                .bg(hsla(0., 0., 0., 0.25))
                .on_click(cx.listener(|w, _, win, cx| w.close_overlay(win, cx)))
                .child(
                    column()
                        .id("overlay-box")
                        .w(px(620.))
                        .max_h(px(520.))
                        // the box is not stretched over the height of the window
                        .self_start()
                        .rounded(cx.theme().radius_lg)
                        .border_1()
                        .border_color(cx.theme().border)
                        .bg(cx.theme().popover)
                        .shadow_lg()
                        .overflow_hidden()
                        .on_click(|_, _, cx| cx.stop_propagation())
                        .capture_key_down(cx.listener(|w, e: &KeyDownEvent, win, cx| {
                            match e.keystroke.key.as_str() {
                                "down" => w.move_pick(1, cx),
                                "up" => w.move_pick(-1, cx),
                                "escape" => w.close_overlay(win, cx),
                                _ => return,
                            }
                            cx.stop_propagation();
                        }))
                        .child(
                            div()
                                .px_4()
                                .pt_3()
                                .text_xs()
                                .text_color(muted)
                                .child(o.purpose.title()),
                        )
                        .child(div().p_2().child(Input::new(&o.input).appearance(false)))
                        .children(
                            o.error
                                .clone()
                                .map(|e| div().px_4().pb_3().text_sm().text_color(danger).child(e)),
                        )
                        .when(!prompt, |d| {
                            d.child(list).when(n == 0, |d| {
                                d.child(
                                    div()
                                        .px_4()
                                        .pb_3()
                                        .text_sm()
                                        .text_color(muted)
                                        .child("Nothing fits"),
                                )
                            })
                        }),
                ),
        )
    }
}

fn tree_row(me: &Entity<Workbench>, n: &Node, cx: &mut App) -> AnyElement {
    let selected = me.read(cx).selected == n.path;
    let closed = me.read(cx).closed.contains(&n.path);
    let theme = cx.theme();
    let muted = theme.muted_foreground;
    let (path, fold, menu_path) = (n.path.clone(), n.path.clone(), n.path.clone());
    let (a, b, c) = (me.clone(), me.clone(), me.clone());
    row()
        .id(SharedString::from(format!("node:{}", n.path)))
        .role(Role::TreeItem)
        .aria_label(n.path.clone())
        .test_support()
        .h(px(26.))
        .w_full()
        .pl(px(6. + 14. * n.depth as f32))
        .pr_2()
        .gap_1()
        .text_sm()
        .when(selected, |d| d.bg(theme.list_active))
        .hover(|d| d.bg(theme.list_hover))
        .when(!n.active, |d| d.opacity(0.45))
        .child(
            div()
                .id(SharedString::from(format!("fold:{}", n.path)))
                .w(px(16.))
                .when(n.folder, |d| {
                    let icon = if closed {
                        IconName::ChevronRight
                    } else {
                        IconName::ChevronDown
                    };
                    d.child(Icon::new(icon).xsmall()).on_click(move |_, _, cx| {
                        cx.stop_propagation();
                        a.update(cx, |w, cx| {
                            if !w.closed.remove(&fold) {
                                w.closed.insert(fold.clone());
                            }
                            cx.notify();
                        });
                    })
                }),
        )
        .when(n.depth == 0, |d| {
            d.child(
                Icon::new(block_icon(&n.path))
                    .small()
                    .text_color(theme.primary),
            )
        })
        .child(div().child(leaf(&n.path).to_string()))
        .child(
            div()
                .flex_1()
                .truncate()
                .text_xs()
                .text_color(muted)
                .child(n.class.clone()),
        )
        .when(n.absent, |d| {
            d.child(Icon::new(IconName::Ban).xsmall().text_color(theme.danger))
        })
        .children(n.level.map(|l| {
            let c = if l == Level::Error {
                theme.danger
            } else {
                theme.warning
            };
            div().size(px(7.)).rounded_full().bg(c)
        }))
        .on_click(move |_, window, cx| {
            b.update(cx, |w, cx| w.select(path.clone(), window, cx));
        })
        .context_menu(move |menu, _, _| {
            let names = [
                "Add a block",
                "Duplicate block",
                "Rename block",
                "Switch block on or off",
                "",
                "Remove block",
            ];
            names.iter().fold(menu, |menu, name| {
                let Some(k) = COMMANDS.iter().find(|k| k.0 == *name) else {
                    return menu.separator();
                };
                let (me, path, f) = (c.clone(), menu_path.clone(), k.3);
                menu.item(PopupMenuItem::new(k.0).on_click(move |_, window, cx| {
                    me.update(cx, |w, cx| {
                        w.select(path.clone(), window, cx);
                        f(w, window, cx);
                    });
                }))
            })
        })
        .into_any_element()
}

fn size_text(n: u64) -> String {
    match n {
        0..1_000 => format!("{n} B"),
        1_000..1_000_000 => format!("{:.0} kB", n as f64 / 1e3),
        _ => format!("{:.1} MB", n as f64 / 1e6),
    }
}

/// Date and time (UTC) of seconds since 1970, by the civil calendar.
fn date(seconds: u64) -> String {
    let days = (seconds / 86_400) as i64 + 719_468;
    let era = days / 146_097;
    let d = days - era * 146_097;
    let y = (d - d / 1460 + d / 36_524 - d / 146_096) / 365;
    let in_year = d - (365 * y + y / 4 - y / 100);
    let m = (5 * in_year + 2) / 153;
    let day = in_year - (153 * m + 2) / 5 + 1;
    let month = if m < 10 { m + 3 } else { m - 9 };
    let year = y + era * 400 + i64::from(month <= 2);
    let (h, min) = (seconds / 3600 % 24, seconds / 60 % 60);
    format!("{year}-{month:02}-{day:02} {h:02}:{min:02} UTC")
}

impl Render for Workbench {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        // the pictures take the room that a larger window gives
        let body = if self.app_mode {
            h_resizable("app")
                .child(
                    resizable_panel()
                        .size(px(400.))
                        .fixed()
                        .size_range(px(280.)..px(640.))
                        .child(column().size_full().child(self.form_page(cx))),
                )
                .child(resizable_panel().child(self.main_panel(cx)))
                .into_any_element()
        } else {
            h_resizable("work")
                .child(
                    resizable_panel()
                        .size(px(260.))
                        .fixed()
                        .size_range(px(180.)..px(480.))
                        .child(self.left_panel(cx)),
                )
                .child(
                    resizable_panel()
                        .size(px(390.))
                        .fixed()
                        .size_range(px(280.)..px(800.))
                        .child(self.middle_panel(cx)),
                )
                .child(
                    resizable_panel().child(
                        v_resizable("results")
                            .child(resizable_panel().child(self.main_panel(cx)))
                            .child(
                                resizable_panel()
                                    .size(px(210.))
                                    .fixed()
                                    .size_range(px(80.)..px(600.))
                                    .child(self.bottom_panel(cx)),
                            ),
                    ),
                )
                .into_any_element()
        };
        macro_rules! on {
            ($d:expr, $($action:ident => $f:expr),* $(,)?) => {
                $d$(.on_action(cx.listener(|w: &mut Workbench, _: &$action, win, cx| {
                    let f: fn(&mut Workbench, &mut Window, &mut Context<Workbench>) = $f;
                    f(w, win, cx);
                })))*
            };
        }
        let root = column()
            .id("workbench")
            .key_context("Workbench")
            .track_focus(&self.focus)
            .size_full()
            .relative()
            .bg(cx.theme().background)
            .text_color(cx.theme().foreground);
        on!(root,
            Palette => |w, win, cx| w.ask_for(Purpose::Commands, win, cx),
            Save => |w, win, cx| w.save(win, cx),
            SaveAs => |w, win, cx| w.ask_for(Purpose::SaveAs, win, cx),
            NewInput => |w, win, cx| w.ask_for(Purpose::NewFile, win, cx),
            Undo => |w, win, cx| w.undo(true, win, cx),
            Redo => |w, win, cx| w.undo(false, win, cx),
            Check => |w, win, cx| w.check(win, cx),
            MakeMesh => |w, win, cx| w.mesh(win, cx),
            Solve => |w, win, cx| w.solve(win, cx),
            Stop => |w, win, cx| w.stop(win, cx),
            AddBlock => |w, win, cx| w.add(win, cx),
            Remove => |w, win, cx| w.remove(win, cx),
            Duplicate => |w, win, cx| w.duplicate(win, cx),
            Rename => |w, win, cx| w.rename(win, cx),
            ToggleActive => |w, win, cx| w.toggle_active(win, cx),
            ToggleTheme => |w, win, cx| w.toggle_theme(win, cx),
            ToggleApp => |w, _, cx| w.toggle_app(cx),
            KeepVersion => |w, win, cx| w.ask_for(Purpose::Note, win, cx),
            Close => |w, win, cx| w.close_overlay(win, cx),
            ShowText => |w, win, cx| {
                w.middle = Middle::Text;
                w.show_line(win, cx);
                cx.notify();
            },
            ShowSettings => |w, _, cx| {
                w.middle = Middle::Settings;
                cx.notify();
            },
        )
        .child(self.command_bar(cx))
        .child(div().flex_1().min_h_0().child(body))
        .child(self.status_bar(cx))
        .children(self.overlay_layer(cx))
    }
}

#[cfg(test)]
mod tests {
    use super::date;

    #[test]
    fn dates_follow_the_calendar() {
        assert_eq!(date(0), "1970-01-01 00:00 UTC");
        assert_eq!(date(951_782_400), "2000-02-29 00:00 UTC");
        assert_eq!(date(1_798_761_599), "2026-12-31 23:59 UTC");
    }
}
