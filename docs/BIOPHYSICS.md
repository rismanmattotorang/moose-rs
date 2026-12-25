# Biophysics module (`mrs-mod-biophysics`)

Heat transfer in living tissue: the bioheat equation of Pennes, the damage integral of Arrhenius
kinetics, the thermal dose CEM43, heat deposited by light and by electromagnetic fields, and a
table of tissue properties. Requirement F-11 and section 17 of `SPECS.md`; decision D17.

**moose-rs is a simulation platform, not a medical device. The results of this module are not
clinical evidence; any regulated use requires the user's own validation for the context of use
(`SPECS.md` 17.5).**

The classes have no counterpart in MOOSE. Their names and parameters follow its conventions, and
they combine with the ported classes: conduction and storage are `ADHeatConduction` and
`ADHeatConductionTimeDerivative` of the heat transfer module, and heating by a current that the
input solves for is `ADJouleHeatingSource`.

## Equations and units

Temperatures are in kelvin, everything else in SI units.

$$\rho c\,\partial_t T - \nabla\!\cdot(k\nabla T) + \beta\,(T - T_a) = Q_m + Q_\text{dep}$$

| Symbol | Meaning | Unit |
|---|---|---|
| $T$, $T_a$ | temperature of the tissue, of the arterial blood | K |
| $\rho$, $c$, $k$ | density, specific heat, thermal conductivity of the tissue | kg/m³, J/(kg K), W/(m K) |
| $\beta = \rho_b c_b w$ | perfusion coefficient: density and specific heat of blood times the perfusion rate $w$ (m³ of blood per m³ of tissue and second) | W/(m³ K) |
| $Q_m$ | metabolic heat | W/m³ |
| $Q_\text{dep}$ | deposited power | W/m³ |

The perfusion term is a reaction on the temperature (D17). With $k>0$ and $\beta>0$ the weak
form is coercive for every combination of boundary conditions, pure Neumann included (Prop. 12
of the report), which the test `uniform_sources_balance_perfusion` uses: it has no boundary
condition at all.

Deposited power:

| Source | $Q_\text{dep}$ | Class |
|---|---|---|
| Specific absorption rate | $\rho\,\mathrm{SAR}$ | `SARHeatSource` |
| Time-harmonic electric field | $\tfrac12\sigma\lvert E\rvert^2$ (peak amplitude), $\sigma E_\text{rms}^2$ | `ElectricFieldHeatSource` |
| Collimated light | $\mu_a (1-R)\, I(t)\, e^{-\mu_t d}\, g(r)$, $g = e^{-2r^2/w^2}$ or 1 | `BeerLambertHeatSource` |
| Current from a potential of the same input | $\sigma\lvert\nabla\phi\rvert^2$ | `ADJouleHeatingSource` (heat transfer module) |

Damage and dose, integrated at the quadrature points as stateful material properties:

$$\Omega(t) = \int_0^t A\,e^{-E_a/(R\,T)}\,d\tau, \qquad \text{damage fraction } 1-e^{-\Omega}, \qquad \text{survival fraction } e^{-\Omega}$$

$$\mathrm{CEM43}(t) = \frac{1}{60\,\text{s}}\int_0^t R_\text{CEM}^{\,T_b - T}\,d\tau, \qquad R_\text{CEM} = 0.5 \text{ for } T \ge T_b,\; 0.25 \text{ below}, \qquad T_b = 316.15\ \text{K}$$

Both advance by the step size times the rate at the temperature of the end of the step. This is
exact for a constant temperature and of first order in the step otherwise; choose the step from
the rate of heating.

## Classes

Every class also takes the parameters common to its system (`variable`, `block`, `boundary`, …).
`moose-rs --json` prints the full declarations.

### Kernels

| Class | Residual | Parameters |
|---|---|---|
| `Perfusion`, `ADPerfusion` | $(\psi, \beta (T - T_a))$ | `perfusion` (property or number, W/(m³ K), default `perfusion`), `arterial_temperature` (K, default 310.15) |
| `MetabolicHeatSource` | $(\psi, -Q_m)$ | `metabolic_heat` (property or number, W/m³, default `metabolic_heat`) |
| `SARHeatSource` | $(\psi, -\rho\,\mathrm{SAR})$ | `sar` (variable or number, W/kg, required), `density` (property or number, default `density`) |
| `ElectricFieldHeatSource` | $(\psi, -s\,\sigma E^2)$ | `electric_field` (variable or number, V/m, required), `electrical_conductivity` (property or number, S/m), `amplitude` (`PEAK`: $s=\tfrac12$, default; `RMS`: $s=1$) |
| `BeerLambertHeatSource` | $(\psi, -Q)$ | `absorption_coefficient` (1/m, required), `attenuation_coefficient` (1/m, default: the absorption coefficient), `irradiance` (function or number, W/m², required), `specular_reflectance` (default 0), `surface_point` (default origin), `direction` (default $x$), `beam_radius` (m, $1/e^2$ radius; plane wave without it) |

The Jacobians come from forward-mode differentiation of the same code as the residual, as for
every kernel of moose-rs (invariant 3); none is written by hand.

The Beer–Lambert law describes a beam that is attenuated along its axis. It is a model for
wavelengths and tissues where absorption dominates scattering; it is not a model of light
diffusion (`OpticalDiffusion` of the specification is not written).

### Materials

| Class | Declares | Parameters |
|---|---|---|
| `TissueProperties` | `thermal_conductivity`, `density`, `specific_heat`, `perfusion` (name can be changed), `metabolic_heat` | `tissue` (`MUSCLE`, `LIVER`, `FAT`, `SKIN`; required), `blood_density` (1050 kg/m³), `blood_specific_heat` (3617 J/(kg K)), `perfusion_name` (default `perfusion`) |
| `ArrheniusDamage` | `damage_integral`, `damage_fraction`, `survival_fraction` | `temperature` (K), `frequency_factor` ($A$, 1/s), `activation_energy` ($E_a$, J/mol); all required |
| `ThermalDoseCEM43` | `cem43` (minutes) | `temperature` (K, required), `breakpoint` (316.15 K), `r_above` (0.5), `r_below` (0.25) |
| `PerfusionShutdown` | `perfusion` | `baseline_perfusion` (property or number, required), `damage_fraction` (property), `threshold` (required) |

`PerfusionShutdown` sets the perfusion to zero where the damage fraction of the current step has
reached the threshold. With `TissueProperties`, give the table's perfusion another name
(`perfusion_name = baseline_perfusion`) and pass that name to `baseline_perfusion`.

### Postprocessors

| Class | Value | Parameters |
|---|---|---|
| `DamageVolume` | measure of the region with `damage_fraction` $\ge$ `threshold`, decided at the quadrature points | `damage_fraction` (property), `threshold` (default $1-1/e$, the fraction at $\Omega=1$) |

To write a property to the Exodus file, use `MaterialRealAux` on a constant monomial variable,
as `examples/bioheat_ablation.i` does.

## Sources of the numbers

### Tissue table

Every value of `TissueProperties` is the average that the IT'IS database gives for the tissue;
the table in the code (`crates/mrs-mod-biophysics/src/tissue.rs`, public as
`mrs_mod_biophysics::TISSUES`) also holds the standard deviation and the number of studies. The
values were read from the pages of the database on 25 December 2026.

> Baumgartner C, Hasgall PA, Di Gennaro F, Neufeld E, Lloyd B, Gosselin MC, Payne D,
> Klingenböck A, Kuster N: *IT'IS Database for thermal and electromagnetic parameters of
> biological tissues*, Version 5.0, 21 August 2025, DOI 10.13099/VIP21000-05-0,
> itis.swiss/database.

Average ± standard deviation (number of studies):

| Tissue | Density, kg/m³ | Heat capacity, J/(kg K) | Thermal conductivity, W/(m K) | Heat transfer rate, ml/(min kg) | Heat generation rate, W/kg |
|---|---|---|---|---|---|
| Muscle | 1090 ± 55 (14) | 3421 ± 460 (5) | 0.49 ± 0.04 (8) | 37 ± 13 (58) | 0.91 ± 0.03 (58) |
| Liver | 1079 ± 56 (16) | 3540 ± 119 (5) | 0.52 ± 0.03 (9) | 860 ± 170 (50) | 9.93 ± 0.20 (50) |
| Fat | 911 ± 51 (23) | 2348 ± 372 (6) | 0.21 ± 0.02 (8) | 33 ± 13 (12) | 0.51 ± 0.02 (12) |
| Skin | 1109 ± 38 (10) | 3391 ± 233 (4) | 0.37 ± 0.06 (8) | 106 ± 37 (12) | 1.65 ± 0.06 (12) |
| Blood | 1050 ± 19 (584) | 3617 ± 301 (3) | 0.52 ± 0.03 (7) | — | — |

Derived by the material: $\beta = \rho_b c_b\, w\, \rho \cdot 10^{-6}/60$ with the heat transfer
rate $w$ in ml/(min kg), and $Q_m = g\,\rho$ with the heat generation rate $g$. For muscle,
$\beta = 1050 \cdot 3617 \cdot 37 \cdot 1090 \cdot 10^{-6}/60 = 2552.8$ W/(m³ K).

The material uses the averages. The standard deviations are available to a study through the
Rust table (`Measured::interval`); the input class does not sample them. The database also holds
electrical properties, which depend on frequency; they are not in the table, so
`electrical_conductivity` is always the user's.

### Damage and dose parameters

No damage parameter has a default. The examples and tests use the values of Henriques for skin,
$A = 3.1\cdot10^{98}$ 1/s and $E_a = 6.28\cdot10^{5}$ J/mol:

> Henriques FC: Studies of thermal injury V. The predictability and the significance of
> thermally induced rate processes leading to irreversible epidermal injury. *Archives of
> Pathology* 43 (1947) 489–502.

They were derived for skin; other tissues need their own published pair.

The thermal dose and its two bases are those of

> Sapareto SA, Dewey WC: Thermal dose determination in cancer therapy. *International Journal
> of Radiation Oncology, Biology, Physics* 10 (1984) 787–800.

The bioheat equation is that of

> Pennes HH: Analysis of tissue and arterial blood temperatures in the resting human forearm.
> *Journal of Applied Physiology* 1 (1948) 93–122.

