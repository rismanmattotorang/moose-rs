// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! What a user object sees of the running problem.

use crate::{Exec, PpTerm, Problem};
use mrs_assembly::Scratch;
use mrs_core::{Error, Result};
use mrs_fe::inverse_map;
use mrs_mesh::{Mesh, Point};
use mrs_objects::{Coupled, Ctx, Held, Place, Postprocessor, Qp, Visit, World};
use std::cell::OnceCell;

struct View<'a> {
    ids: OnceCell<Vec<u32>>,
    /// The mesh displaced by the solution, if the object acts there.
    moved: OnceCell<Mesh>,
    p: &'a Problem,
    term: &'a PpTerm,
    flag: Exec,
}

impl Problem {
    pub(crate) fn user_object(&self, i: usize, flag: Exec, held: &mut Held) -> Result<()> {
        let term = &self.pps[i];
        let Postprocessor::User(obj) = &term.obj else {
            return Ok(());
        };
        obj.run(
            &View {
                ids: OnceCell::new(),
                moved: OnceCell::new(),
                p: self,
                term,
                flag,
            },
            held,
        )
    }
}

impl View<'_> {
    fn sweep(
        &self,
        places: impl Iterator<Item = (usize, Option<usize>)>,
        visit: Visit,
    ) -> Result<()> {
        let st = self.p.fields.state();
        let mut s = Scratch::<f64>::default();
        for (elem, side) in places {
            self.p
                .asm
                .reinit_on(&self.p.physics, &st, (elem, side, self.term.moved), &mut s)?;
            let mut at = Place {
                elem,
                side,
                centroid: (self.p.asm).centroid_at(&self.p.physics, &st, elem, self.term.moved),
                measure: s.geom.jxw[..s.batch.len()].iter().sum(),
                qp: 0,
            };
            for q in 0..s.batch.len() {
                at.qp = q;
                visit(&at, &s.batch.at(q), s.geom.jxw[q]);
            }
        }
        Ok(())
    }
}

impl World for View<'_> {
    fn ctx(&self) -> Ctx<'_> {
        self.p.fields.ctx()
    }
    fn mesh(&self) -> &Mesh {
        if !self.term.moved || self.p.physics.displacements.is_empty() {
            return self.p.asm.mesh();
        }
        let displaced = || (self.p.asm).displaced(&self.p.physics, &self.p.fields.state());
        self.moved.get_or_init(displaced)
    }
    fn name(&self) -> &str {
        &self.term.name
    }
    fn blocks(&self) -> &[i32] {
        &self.term.blocks
    }
    fn boundaries(&self) -> &[i32] {
        &self.term.boundaries
    }
    fn flag(&self) -> u8 {
        self.flag.0
    }
    fn counts(&self) -> [usize; 4] {
        let p = self.p;
        let [n, m] = [p.asm.dofs().n_dofs, p.asm.aux().n_dofs];
        [n, m, p.nonlinear_its, p.linear_its]
    }
    fn volumes(&self, visit: Visit) -> Result<()> {
        let mesh = self.mesh();
        let on = |e: &usize| self.term.blocks.contains(&mesh.subdomain[*e]);
        self.sweep((0..mesh.n_elems()).filter(on).map(|e| (e, None)), visit)
    }
    fn sides(&self, visit: Visit) -> Result<()> {
        if self.term.boundaries.is_empty() {
            return Err(Error::input(format!(
                "missing required parameter 'boundary' of '{}'",
                self.term.name
            )));
        }
        for &b in &self.term.boundaries {
            self.sides_of(b, visit)?;
        }
        Ok(())
    }
    fn sides_of(&self, boundary: i32, visit: Visit) -> Result<()> {
        let sides = self.mesh().side_sets.get(&boundary).into_iter().flatten();
        self.sweep(sides.map(|&(e, s)| (e as usize, Some(s as usize))), visit)
    }
    fn nodes(&self, visit: &mut dyn FnMut(u32, &Qp<f64>)) {
        let st = self.p.fields.state();
        let (mut v, mut w) = (Vec::new(), Vec::new());
        for n in self.p.term_nodes(self.term) {
            self.p.asm.at_node::<f64>(&st, n, &mut v, &mut w);
            let x = (self.p.asm).node_at(&self.p.physics, &st, n, self.term.moved);
            let q = Qp::at_node(x, &v, &w);
            visit(n, &q);
        }
    }
    fn node_id(&self, node: u32) -> u32 {
        self.ids.get_or_init(|| self.mesh().renumbered_nodes())[node as usize]
    }
    fn at_node(&self, v: Coupled, node: u32) -> bool {
        matches!(v, Coupled::Const(_)) || self.p.nodal_dof(v, node).is_some()
    }
    fn sample(&self, v: Coupled, p: Point) -> Result<Option<f64>> {
        self.p.sample_in(self.mesh(), v, p)
    }
    fn elements_at(&self, p: Point) -> Vec<usize> {
        let of = |e: &usize| mrs_assembly::locate(self.mesh(), *e, p).is_some();
        (0..self.mesh().n_elems()).filter(of).collect()
    }
    fn on_side(&self, e: usize, side: usize, p: Point) -> bool {
        let mesh = self.mesh();
        let nodes = mesh.side_nodes(e, side);
        let c: Vec<Point> = nodes.iter().map(|&n| mesh.nodes[n as usize]).collect();
        // libMesh's tolerance for a point of an element
        inverse_map(mesh.types[e].side_type(side), &c, p, 1e-6).is_some()
    }
    fn warn(&self, text: &str) -> Result<()> {
        self.p.warn(text)
    }
}

impl Problem {
    /// Prints a warning, or returns it as an error if the user asked for that.
    pub(crate) fn warn(&self, text: &str) -> Result<()> {
        if self.error_on_warning {
            return Err(Error::input(text));
        }
        self.say(format_args!("*** Warning ***\n{text}\n"));
        Ok(())
    }
}
