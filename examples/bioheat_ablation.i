# Laser heating of perfused liver tissue with thermal damage (bioheat equation of Pennes).
#
#   rho c dT/dt - div(k grad T) + beta (T - T_a) = Q_m + Q_laser
#
# A Gaussian beam enters the left face at mid-height and is absorbed along x (Beer-Lambert).
# The damage integral of Arrhenius kinetics and the thermal dose CEM43 are integrated in time;
# perfusion stops where the tissue is damaged. Temperatures in kelvin, SI units.
#
# Sources of the numbers: thermal properties, perfusion and metabolic heat are the averages for
# liver of the IT'IS database, version 5.0 (docs/BIOPHYSICS.md). The damage parameters are those
# of Henriques (1947), which were derived for skin; replace them for the tissue of interest.
# The optical coefficients and the irradiance are illustrative, not measurements.
#
# moose-rs is not a medical device; this result is not clinical evidence.
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 40
  ny = 40
  xmax = 0.04
  ymax = 0.04
[]

[Variables]
  [T]
    initial_condition = 310.15 # 37 C
  []
[]

[AuxVariables]
  [damage]
    order = CONSTANT
    family = MONOMIAL
  []
  [cem43]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[Kernels]
  [storage]
    type = ADHeatConductionTimeDerivative
    variable = T
  []
  [conduction]
    type = ADHeatConduction
    variable = T
  []
  [perfusion]
    type = Perfusion
    variable = T
    arterial_temperature = 310.15
  []
  [metabolism]
    type = MetabolicHeatSource
    variable = T
  []
  [laser]
    type = BeerLambertHeatSource
    variable = T
    absorption_coefficient = 100 # 1/m, illustrative
    irradiance = 'if(t<=90, 5e4, 0)' # W/m^2 on the axis, on for 90 s; illustrative
    beam_radius = 3e-3
    surface_point = '0 0.02 0'
    direction = '1 0 0'
  []
[]

[AuxKernels]
  [damage]
    type = MaterialRealAux
    variable = damage
    property = damage_fraction
  []
  [cem43]
    type = MaterialRealAux
    variable = cem43
    property = cem43
  []
[]

[BCs]
  [core]
    type = DirichletBC
    variable = T
    boundary = right
    value = 310.15
  []
[]

[Materials]
  [liver]
    type = TissueProperties
    tissue = liver
    perfusion_name = baseline_perfusion
  []
  [damage]
    type = ArrheniusDamage
    temperature = T
    frequency_factor = 3.1e98 # 1/s, Henriques 1947
    activation_energy = 6.28e5 # J/mol, Henriques 1947
  []
  [dose]
    type = ThermalDoseCEM43
    temperature = T
  []
  [shutdown]
    type = PerfusionShutdown
    baseline_perfusion = baseline_perfusion
    threshold = 0.63 # damage integral of one
  []
[]

[Postprocessors]
  [T_max]
    type = NodalExtremeValue
    variable = T
  []
  [damaged_area]
    type = DamageVolume # m^2 in this plane model
  []
  [cem43_max]
    type = ElementExtremeValue
    variable = cem43
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  dt = 2
  end_time = 120
[]

[Outputs]
  exodus = true
  csv = true
[]
