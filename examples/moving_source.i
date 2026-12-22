# A heat source runs once around a plate whose conductivity falls with temperature.
# The problem is nonlinear; the Jacobian comes from automatic differentiation.
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 80
  ny = 80
  xmin = -0.05
  xmax = 0.05
  ymin = -0.05
  ymax = 0.05
[]

[Variables]
  [T]
    initial_condition = 300
  []
[]

[Functions]
  [spot] # W/m^3, 4 mm wide, on a circle of 30 mm radius
    type = ParsedFunction
    expression = 'q*exp(-((x-r*cos(w*t))^2+(y-r*sin(w*t))^2)/(2*s^2))'
    symbol_names = 'q r w s'
    symbol_values = '8e8 0.03 0.31415926 0.004'
  []
[]

[Kernels]
  [storage]
    type = CoefTimeDerivative
    variable = T
    Coefficient = 3.6e6 # rho cp, J/(m^3 K)
  []
  [conduction]
    type = ADMatDiffusion
    variable = T
    diffusivity = k
  []
  [source]
    type = ADBodyForce
    variable = T
    function = spot
  []
[]

[Materials]
  [k] # W/(m K)
    type = ADParsedMaterial
    property_name = k
    coupled_variables = T
    expression = '20+30*exp(-(T-300)/400)'
  []
[]

[BCs]
  [edge]
    type = ADDirichletBC
    variable = T
    boundary = 'left right bottom top'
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
  type = Transient
  dt = 0.2
  end_time = 20
  solve_type = NEWTON
[]

[Outputs]
  exodus = true
  csv = true
[]
