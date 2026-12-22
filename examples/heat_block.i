# Transient heat conduction in a steel block, heated by a source that decays in time.
# The left side is held at 300 K, the right side loses heat to air.
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 40
  ny = 20
  xmax = 0.10
  ymax = 0.05
[]

[Variables]
  [T]
    initial_condition = 300
  []
[]

[Kernels]
  [storage]
    type = CoefTimeDerivative
    variable = T
    Coefficient = 3.9e6 # rho cp, J/(m^3 K)
  []
  [conduction]
    type = MatDiffusion
    variable = T
    diffusivity = k
  []
  [source]
    type = BodyForce
    variable = T
    function = '5e6*exp(-t/60)' # W/m^3
  []
[]

[BCs]
  [cold]
    type = DirichletBC
    variable = T
    boundary = left
    value = 300
  []
  [air]
    type = PenaltyDirichletBC # h (T - T_air)
    variable = T
    boundary = right
    value = 293
    penalty = 50 # h, W/(m^2 K)
  []
[]

[Materials]
  [steel]
    type = GenericConstantMaterial
    prop_names = k
    prop_values = 45 # W/(m K)
  []
[]

[Postprocessors]
  [T_max]
    type = NodalExtremeValue
    variable = T
  []
  [T_mean]
    type = ElementAverageValue
    variable = T
  []
[]

[Executioner]
  type = Transient
  dt = 10
  end_time = 300
  solve_type = NEWTON
[]

[Outputs]
  exodus = true
  csv = true
[]
