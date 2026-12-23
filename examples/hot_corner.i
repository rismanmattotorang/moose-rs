# A cooled block with a hot base and a source in one corner.
[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 24
  ny = 16
  nz = 10
  xmax = 0.12
  ymax = 0.08
  zmax = 0.05
[]
[Variables]
  [T]
  []
[]
[Functions]
  [spot]
    type = ParsedFunction
    expression = '4e7*exp(-((x-0.09)^2+(y-0.05)^2+(z-0.04)^2)/(2*0.012^2))'
  []
[]
[Kernels]
  [conduction]
    type = MatDiffusion
    variable = T
    diffusivity = k
  []
  [source]
    type = BodyForce
    variable = T
    function = spot
  []
[]
[Materials]
  [steel]
    type = GenericConstantMaterial
    prop_names = k
    prop_values = 45
  []
[]
[BCs]
  [base]
    type = DirichletBC
    variable = T
    boundary = back
    value = 400
  []
  [side]
    type = DirichletBC
    variable = T
    boundary = left
    value = 300
  []
[]
[Postprocessors]
  [T_max]
    type = NodalExtremeValue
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
