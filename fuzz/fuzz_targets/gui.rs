//! What the workbench reads: inputs with their places, scenes, tables, output of the solver, forms.
#![no_main]
use libfuzzer_sys::fuzz_target;
use mrs_gui_core::{chart::Table, document::Document, field::Scene, progress::Progress};

fuzz_target!(|bytes: &[u8]| {
    if let Some(s) = Scene::from_bytes(bytes) {
        assert_eq!(Scene::from_bytes(&s.to_bytes()).map(|t| t.triangles), Some(s.triangles));
    }
    let Ok(text) = std::str::from_utf8(bytes) else { return };
    let d = Document::new(text);
    for f in &d.outline().fields {
        assert!(d.text().get(f.value.clone()).is_some(), "values lie in the text");
    }
    let _ = Table::parse(text);
    let mut p = Progress::default();
    text.lines().for_each(|l| p.read(l));
});
