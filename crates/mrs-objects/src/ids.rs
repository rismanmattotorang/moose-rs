// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Objects that read further numbers of the elements (`ElementIDInterface`): auxiliary kernels,
//! integrals by number, and those of the test application that count elements.

use crate::build::{Base, Build, Builder, Class};
use crate::postprocessors::Postprocessor;
use crate::user::user;
use crate::{Aux, Coupled, Ctx, Material, MaterialObj, Prop, Qp};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_mesh::{NO_ID, combinations};
use mrs_params::{InputParameters, Ty};
use std::collections::BTreeMap;
use std::sync::Arc;

type Ids = Arc<Vec<u64>>;
type R = Result<Postprocessor>;

impl Build<'_> {
    /// The numbers of the elements that a parameter names; the first name counts.
    fn ids(&self, param: &str) -> Result<Ids> {
        match self.p.strs(param).first() {
            Some(n) => self.ids_named(param, n),
            None => Err(self.p.err(
                param,
                format_args!("{param} does not have enough integer names"),
            )),
        }
    }
    fn ids_named(&self, param: &str, name: &str) -> Result<Ids> {
        self.env.ids.get(name).cloned().ok_or_else(|| {
            self.p.err(
                param,
                format_args!(
                    "Mesh does not have an element integer names as {name} but required by {}",
                    self.p.name
                ),
            )
        })
    }
}

fn none() -> InputParameters {
    InputParameters::new()
}

/// `ExtraElementIDAux`, which gives -1 where there is no number, and `ElementIntegerAux`.
struct Number(Ids, f64);
impl Aux for Number {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        match self.0[q.elem as usize] {
            NO_ID => self.1,
            id => id as f64,
        }
    }
}
fn p_extra() -> InputParameters {
    none().req("extra_id_name", Ty::Strs, "The extra ID name in the mesh")
}
fn extra(b: &mut Build) -> Result<Box<dyn Aux>> {
    if b.is_nodal(b.variable()?) {
        let text = "This AuxKernel only supports Elemental fields";
        return Err(b.p.err("variable", text));
    }
    Ok(Box::new(Number(b.ids("extra_id_name")?, -1.0)))
}
fn p_integer() -> InputParameters {
    none().opt(
        "integer_names",
        Ty::Strs,
        "Element integers to be retrieved",
    )
}
fn integer(b: &mut Build) -> Result<Box<dyn Aux>> {
    if b.is_nodal(b.variable()?) {
        return Err(b
            .p
            .obj_err("ElementIntegerAux must be for an elemental variable"));
    }
    Ok(Box::new(Number(b.ids("integer_names")?, NO_ID as f64)))
}

/// `ElementNormalAux`: a component of the normals of the elements.
struct Normal(Vec<f64>);
impl Aux for Normal {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        self.0[q.elem as usize]
    }
}
fn p_normal() -> InputParameters {
    none()
        .req("component", Ty::Enum("x=0 y=1 z=2"), "The component to compute")
        .def("3D_default", Ty::Point, "0 0 1", "The value that will be produced for 3D elements, since such elements do not have a 'normal direction'")
        .def("1D_perp", Ty::Point, "0 0 1", "The normal for all 1D elements will be perpendicular to this vector")
}
fn normal(b: &mut Build) -> Result<Box<dyn Aux>> {
    if b.is_nodal(b.variable()?) {
        let text = "The variable must be an elemental variable";
        return Err(b.p.err("variable", text));
    }
    let given = |param: &str| match b.p.point(param)? {
        [0.0, 0.0, 0.0] => Err(b.p.err(param, "Must not be the zero vector")),
        v => Ok(v),
    };
    let (line, solid) = (given("1D_perp")?, given("3D_default")?);
    let k = match b.p.option("component")?.as_str() {
        "X" | "0" => 0,
        "Y" | "1" => 1,
        _ => 2,
    };
    let Some(m) = b.env.mesh.clone() else {
        return Err(b.p.obj_err("there is no mesh"));
    };
    let value = |e: usize| {
        let x = |i: usize| m.nodes[m.elem(e)[i] as usize];
        let step = |i: usize| [0, 1, 2].map(|k| x(i + 1)[k] - x(i)[k]);
        // of the nodes in their order, those in the middle of sides included
        let parts: Vec<[f64; 3]> = match m.types[e].dim() {
            1 => (0..m.elem(e).len() - 1)
                .map(|i| cross(step(i), line))
                .collect(),
            2 => (0..m.elem(e).len() - 2)
                .map(|i| cross(step(i), step(i + 1)))
                .collect(),
            _ => vec![solid],
        };
        let n = [0, 1, 2].map(|k| parts.iter().map(|p| p[k]).sum::<f64>());
        n[k] / (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
    };
    Ok(Box::new(Normal((0..m.n_elems()).map(value).collect())))
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `ConstantIDMaterial` of the test application: a value for each number.
struct ByNumber(Ids, Vec<f64>);
impl Material for ByNumber {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out[0] = T::cst(self.1[self.0[q.elem as usize] as usize]);
    }
}
fn p_by_number() -> InputParameters {
    none()
        .req("prop_name", Ty::Str, "The name of the property")
        .req(
            "prop_values",
            Ty::Reals,
            "List of values to be used for property values based on element integer",
        )
        .req("id_name", Ty::Strs, "The element integer name")
}
fn by_number(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let (ids, values) = (b.ids("id_name")?, b.p.reals("prop_values")?);
    if let Some(i) = ids.iter().find(|&&i| i >= values.len() as u64) {
        let text = format_args!("there is no value for elements with number {}", *i as i64);
        return Err(b.p.err("prop_values", text));
    }
    let name = b.p.str("prop_name")?;
    b.declare(&name, 1)?;
    Ok(Box::new(ByNumber(ids, values)))
}

/// What `ElementCounterWithID` and its relatives of the test application count.
#[derive(Clone, Copy, PartialEq)]
enum Count {
    Elements,
    Sides,
    /// Sides between elements with different numbers, for both.
    Changes,
    /// Both sides of an interface apart.
    Interface,
}
fn p_count() -> InputParameters {
    none().req("id_name", Ty::Strs, "The element integer name")
}
fn p_count_sides() -> InputParameters {
    let on = "The list of boundaries (ids or names) from the mesh where this object applies";
    p_count().req("boundary", Ty::Strs, on)
}
fn count(b: &mut Build, what: Count) -> R {
    let ids = b.ids("id_name")?;
    user(move |w, held| {
        let m = w.mesh();
        let inside = |e: usize| w.blocks().contains(&m.subdomain[e]);
        let mut found: BTreeMap<u64, [f64; 2]> = (ids.iter().enumerate())
            .filter(|(e, _)| what != Count::Elements || inside(*e))
            .map(|(_, &i)| (i, [0.0; 2]))
            .collect();
        let mut add = |e: usize, k: usize| {
            if let Some(n) = found.get_mut(&ids[e]) {
                n[k] += 1.0;
            }
        };
        let sides = w.boundaries().iter().flat_map(|b| m.side_sets.get(b));
        let sides = sides.flatten().map(|&(e, s)| (e as usize, s as usize));
        match what {
            Count::Elements => (0..m.n_elems())
                .filter(|&e| inside(e))
                .for_each(|e| add(e, 0)),
            Count::Sides => sides.for_each(|(e, _)| add(e, 0)),
            Count::Interface => {
                let nb = m.neighbors();
                for (e, s) in sides {
                    if let Some(o) = nb[e][s] {
                        add(e, 0);
                        add(o as usize, 1);
                    }
                }
            }
            Count::Changes => {
                for (e, nb) in m.neighbors().iter().enumerate().filter(|(e, _)| inside(*e)) {
                    for o in nb.iter().flatten().map(|&o| o as usize) {
                        if e < o && ids[e] != ids[o] {
                            add(e, 0);
                            add(o, 0);
                        }
                    }
                }
            }
        }
        let column = |k: usize| found.values().map(|n| n[k]).collect();
        let mut out = vec![
            ("id", found.keys().map(|&i| i as f64).collect()),
            ("nelem", column(0)),
        ];
        if what == Count::Interface {
            out.push(("neighbor_nelem", column(1)));
        }
        held.set(out);
        Ok(())
    })
}

/// `ExtraIDIntegralVectorPostprocessor`: integrals over the elements of each combination of
/// numbers.
fn p_integral() -> InputParameters {
    none()
        .opt(
            "variable",
            Ty::Strs,
            "The names of the variables that this VectorPostprocessor operates on",
        )
        .opt(
            "mat_prop",
            Ty::Strs,
            "The names of material properties that this VectorPostprocessor operates on",
        )
        .req(
            "id_name",
            Ty::Strs,
            "List of extra element ID names by which to separate integral(s).",
        )
        .def(
            "average",
            Ty::Bool,
            false,
            "Whether or not to compute volume average",
        )
        // for use as a functor
        .unported(&["spatial_value_name"])
}
fn integral(b: &mut Build) -> R {
    let names = b.p.strs("id_name");
    let ids: Vec<Ids> = (names.iter().map(|n| b.ids_named("id_name", n))).collect::<Result<_>>()?;
    let (variables, properties) = (b.p.strs("variable"), b.p.strs("mat_prop"));
    if variables.is_empty() && properties.is_empty() {
        return Err(b
            .p
            .obj_err("Neither 'variable' nor 'mat_prop' was specified."));
    }
    let vars: Vec<Coupled> = b.coupled_list("variable")?;
    let props = properties.iter().map(|n| b.prop_named(n));
    let props: Vec<Prop> = props.collect::<Result<_>>()?;
    let average = b.p.bool("average")?;
    let titles: Vec<String> = (names.iter().enumerate())
        .map(|(i, n)| format!("Level-{i}-{n}"))
        .chain(variables)
        .chain(properties)
        .collect();
    user(move |w, held| {
        let m = w.mesh();
        let part: Vec<bool> = (m.subdomain.iter())
            .map(|b| w.blocks().contains(b))
            .collect();
        let columns: Vec<&[u64]> = ids.iter().map(|i| &i[..]).collect();
        let (group, all) = combinations(&columns, &part);
        let mut sums = vec![vec![0.0; all.len()]; vars.len() + props.len()];
        let mut volumes = vec![0.0; all.len()];
        w.volumes(&mut |at, q, jxw| {
            let Some(g) = group[at.elem] else {
                return;
            };
            let values = (vars.iter().map(|&v| q.val(v))).chain(props.iter().map(|&p| q.prop(p)));
            for (sum, v) in sums.iter_mut().zip(values) {
                sum[g] += jxw * v;
            }
            volumes[g] += jxw;
        })?;
        if average {
            for sum in &mut sums {
                sum.iter_mut().zip(&volumes).for_each(|(s, v)| *s /= v);
            }
        }
        let levels = (0..ids.len()).map(|k| all.iter().map(|c| c[k] as f64).collect());
        held.columns = titles.iter().cloned().zip(levels.chain(sums)).collect();
        Ok(())
    })
}

const fn vpp(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(
        name,
        Base::VectorPostprocessor,
        p,
        Builder::Postprocessor(b),
    )
}
pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        "ExtraElementIDAux",
        Base::AuxKernel,
        p_extra,
        Builder::Aux(extra),
    ),
    Class::new(
        "ElementIntegerAux",
        Base::AuxKernel,
        p_integer,
        Builder::Aux(integer),
    ),
    Class::new(
        "ElementNormalAux",
        Base::AuxKernel,
        p_normal,
        Builder::Aux(normal),
    ),
    Class::new(
        "ConstantIDMaterial",
        Base::Material,
        p_by_number,
        Builder::Material(by_number),
    ),
    vpp("ElementCounterWithID", p_count, |b| {
        count(b, Count::Elements)
    }),
    vpp("SideElementCounterWithID", p_count_sides, |b| {
        count(b, Count::Sides)
    }),
    vpp("InternalSideElementCounterWithID", p_count, |b| {
        count(b, Count::Changes)
    }),
    vpp("InterfaceElementCounterWithID", p_count_sides, |b| {
        count(b, Count::Interface)
    }),
    vpp("ExtraIDIntegralVectorPostprocessor", p_integral, integral),
];
