// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Classes that inputs may still name as they were called before.

use mrs_hit::{Data, Node};

/// Old and new names, from the uses of `registerMooseObjectRenamed` in MOOSE.
const NAMES: &[(&str, &str)] = &[
    ("GhostingAux", "GhostingFromUOAux"),
    ("NumPicardIterations", "NumFixedPointIterations"),
    ("FunctorElementalAux", "FunctorAux"),
    ("ADFunctorElementalAux", "FunctorAux"),
    ("PorousFlowElementNormal", "ElementNormalAux"),
    ("ElemExtraIDAux", "ExtraElementIDAux"),
    ("SelfAux", "ProjectionAux"),
    ("UserForcingFunction", "BodyForce"),
    ("VariableOldValueBoundsAux", "VariableOldValueBounds"),
    ("ConstantBoundsAux", "ConstantBounds"),
    ("FVScalarLagrangeMultiplier", "FVIntegralValueConstraint"),
    ("MaterialConverter", "MaterialADConverter"),
    (
        "RankTwoTensorMaterialConverter",
        "RankTwoTensorMaterialADConverter",
    ),
    (
        "RankFourTensorMaterialConverter",
        "RankFourTensorMaterialADConverter",
    ),
    ("LagrangeVecDirichletBC", "VectorDirichletBC"),
    (
        "LagrangeVecFunctionDirichletBC",
        "VectorFunctionDirichletBC",
    ),
    ("VectorNeumannBC", "DirectionalNeumannBC"),
    ("ExplodeMeshGenerator", "BreakMeshByElementGenerator"),
    ("PatchMeshGenerator", "ExamplePatchMeshGenerator"),
    (
        "AllSideSetsByNormalsGenerator",
        "SideSetsFromAllNormalsGenerator",
    ),
    (
        "ElementSubdomainIDGenerator",
        "SubdomainPerElementGenerator",
    ),
    ("StitchedMeshGenerator", "StitchMeshGenerator"),
    ("FancyExtruderGenerator", "AdvancedExtruderGenerator"),
    (
        "NearestPointLayeredSideFluxAverage",
        "NearestPointLayeredSideDiffusiveFluxAverage",
    ),
    ("LayeredSideFluxAverage", "LayeredSideDiffusiveFluxAverage"),
    ("ElementPropertyReadFile", "PropertyReadFile"),
    ("GeometrySphere", "MoveNodesToSphere"),
    ("MaterialVectorPostprocessor", "ElementMaterialSampler"),
    ("VolumeHistogram", "VariableValueVolumeHistogram"),
    ("CSVReader", "CSVReaderVectorPostprocessor"),
    ("NumElems", "NumElements"),
    ("SideFluxAverage", "SideDiffusiveFluxAverage"),
    ("ADSideFluxAverage", "ADSideDiffusiveFluxAverage"),
    ("NumPicardIterations", "NumFixedPointIterations"),
    ("TotalVariableValue", "TimeIntegratedPostprocessor"),
    ("NodalProxyMaxValue", "NodalMaxValueId"),
    ("SideFluxIntegral", "SideDiffusiveFluxIntegral"),
    ("ADSideFluxIntegral", "ADSideDiffusiveFluxIntegral"),
    (
        "GenericConstantVectorFunctorMaterial",
        "GenericVectorFunctorMaterial",
    ),
    (
        "ADGenericConstantVectorFunctorMaterial",
        "ADGenericVectorFunctorMaterial",
    ),
    (
        "FVPropValPerSubdomainMaterial",
        "PiecewiseByBlockFunctorMaterial",
    ),
    (
        "FVADPropValPerSubdomainMaterial",
        "ADPiecewiseByBlockFunctorMaterial",
    ),
    ("GenericConstantFunctorMaterial", "GenericFunctorMaterial"),
    (
        "ADGenericConstantFunctorMaterial",
        "ADGenericFunctorMaterial",
    ),
    ("GenericFunctionFunctorMaterial", "GenericFunctorMaterial"),
    (
        "ADGenericFunctionFunctorMaterial",
        "ADGenericFunctorMaterial",
    ),
    (
        "MultiAppGeneralFieldNearestNodeTransfer",
        "MultiAppGeneralFieldNearestLocationTransfer",
    ),
    (
        "MultiAppInterpolationTransfer",
        "MultiAppGeometricInterpolationTransfer",
    ),
    (
        "MultiAppMeshFunctionTransfer",
        "MultiAppShapeEvaluationTransfer",
    ),
    ("ADPiecewiseLinear", "PiecewiseLinear"),
    (
        "VectorPostprocessorFunction",
        "PiecewiseLinearFromVectorPostprocessor",
    ),
    ("ScalarSolutionInitialCondition", "ScalarSolutionIC"),
    ("SolutionInitialCondition", "SolutionIC"),
    (
        "ViewfactorVectorPostprocessor",
        "ViewFactorVectorPostprocessor",
    ),
    ("OldNamedKernel", "RenamedKernel"),
];

fn walk(node: &mut Node, notes: &mut Vec<String>) {
    for c in &mut node.children {
        walk(c, notes);
        let Data::Field { name, value, .. } = &mut c.data else {
            continue;
        };
        if name != "type" {
            continue;
        }
        let old = value.trim_matches(['\'', '"']).trim();
        if let Some((old, new)) = NAMES.iter().find(|n| n.0 == old) {
            *value = new.to_string();
            let text = format!("Deprecated Object: {old}\nReplace {old} with {new}");
            if !notes.contains(&text) {
                notes.push(text);
            }
        }
    }
}

/// The input with present names and a note on each old one, unless there is none.
pub(crate) fn replace(root: &Node) -> Option<(Node, Vec<String>)> {
    let (mut new, mut notes) = (root.clone(), Vec::new());
    walk(&mut new, &mut notes);
    (!notes.is_empty()).then_some((new, notes))
}
