# A finite dose of caffeine in a drying aqueous film on skin: stratum corneum, viable epidermis
# and dermis, with clearance by the blood in the dermis.
#
# The unknown is the scaled concentration u = c / K, with K the partition coefficient of a
# layer against the vehicle; u is continuous across the layers, c = K u jumps (SPECS.md, D17):
#
#   K du/dt - div(K D grad u) + K k u = 0,   flux from the film: k_m (C_film - u)
#
# Amounts in kg, lengths in m, times in s. The run covers 24 hours.
#
# Sources of the numbers: the permeability of the stratum corneum is the central value of the
# correlation of Potts and Guy (1992) for caffeine (194.19 g/mol, log Kow -0.07). The half-width
# of its interval, the layer thicknesses, the partition coefficients, the diffusivities of the
# lower layers, the clearance rate, the dose and the film are illustrative and not measurements
# of a product; run the bounds 'lower' and 'upper' before reading anything into the result.
#
# moose-rs is not a medical device; this result is neither clinical evidence nor a safety
# assessment.
[GlobalParams]
  film_thickness = film
  mass_transfer_coefficient = 1e-6 # m/s
[]

[Mesh]
  [line]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 440
    xmax = 1.1e-3
  []
  [corneum]
    type = SubdomainBoundingBoxGenerator
    input = line
    bottom_left = '0 -1 -1'
    top_right = '1.5e-5 1 1'
    block_id = 1
  []
  [epidermis]
    type = SubdomainBoundingBoxGenerator
    input = corneum
    bottom_left = '1.5e-5 -1 -1'
    top_right = '1e-4 1 1'
    block_id = 2
  []
[]

[Functions]
  [film]
    type = DryingFilmThickness
    initial_thickness = 2e-5 # 2 mg/cm^2 of a watery formulation
    evaporation_flux = 2e-5 # kg/(m^2 s)
    solvent_density = 1000
    nonvolatile_fraction = 0.1
  []
[]

[Variables]
  [u]
  []
[]

[AuxVariables]
  [c]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[Kernels]
  [storage]
    type = PartitionedTimeDerivative
    variable = u
  []
  [diffusion]
    type = PartitionedDiffusion
    variable = u
  []
  [clearance]
    type = ClearanceSink
    variable = u
    block = 0
    clearance_rate = 1e-3 # 1/s
  []
[]

[AuxKernels]
  [c]
    type = ConcentrationAux
    variable = c
    scaled = u
  []
[]

[BCs]
  [dose]
    type = FiniteDoseBC
    variable = u
    boundary = left
    vehicle_amount = film_amount
  []
[]

[Materials]
  [corneum]
    type = PottsGuyStratumCorneum
    block = 1
    log_kow = -0.07
    molecular_weight = 194.19
    log_uncertainty = 0.5 # decades, assumed for this example
    estimate = central
    thickness = 1.5e-5
    partition_coefficient = 2
  []
  [epidermis]
    type = GenericConstantMaterial
    block = 2
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '1e-10 1'
  []
  [dermis]
    type = GenericConstantMaterial
    block = 0
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '2e-10 1'
  []
[]

[Postprocessors]
  [film_amount] # kg/m^2 left on the skin
    type = VehicleFilmAmount
    variable = u
    boundary = left
    initial_amount = 4e-4 # 2 % caffeine in 2 mg/cm^2
  []
  [in_corneum]
    type = LayerMass
    variable = u
    block = 1
  []
  [in_epidermis]
    type = LayerMass
    variable = u
    block = 2
  []
  [in_dermis]
    type = LayerMass
    variable = u
    block = 0
  []
  [uptake_rate] # kg/(m^2 s) into the blood
    type = ClearanceRate
    variable = u
    block = 0
    clearance_rate = 1e-3
  []
  [absorbed] # kg/m^2 taken up by the blood
    type = CumulativePermeation
    flux = uptake_rate
  []
  [lag_time]
    type = PermeationLagTime
    flux = uptake_rate
    cumulative = absorbed
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  dt = 600
  end_time = 86400
  nl_rel_tol = 1e-10
[]

[Outputs]
  exodus = true
  csv = true
[]
