# Cosmetics module (`mrs-mod-cosmetics`)

Transport of an active ingredient through layered skin: diffusion with partition between the
layers, a finite dose in a vehicle film that may dry, clearance in the dermis, and the read-outs
of a permeation experiment. Requirement F-12 and section 17 of `SPECS.md`; decision D17.

**moose-rs is a simulation platform, not a medical device. The results of this module are
neither clinical evidence nor a safety assessment; any regulated use requires the user's own
validation for the context of use (`SPECS.md` 17.5).**

The classes have no counterpart in MOOSE. Their names and parameters follow its conventions.

## Equations and units

Concentrations are amounts per volume in one unit of amount throughout (kg or mol); lengths in
m, times in s.

In layer $i$ the concentration obeys $\partial_t c = \nabla\!\cdot(D_i\nabla c) - k_i c$. At an
interface the flux $D\,\nabla c\cdot n$ is continuous and the concentrations are in partition
equilibrium, $c_i/K_i = c_j/K_j$, where $K_i$ is the partition coefficient of layer $i$ against
one reference phase. The unknown of the module is the **scaled concentration** $u = c/K_i$
(D17, Prop. 13 of the report):

$$K_i\,\partial_t u - \nabla\!\cdot(K_i D_i \nabla u) + K_i k_i u = 0$$

$u$ is one continuous variable. The jump of $c$ is the jump of the material property $K$; the
continuity of the flux is the natural condition of the weak form. No interface kernel and no
multiplier is needed, and the amount $\int K u\,dV$ is conserved by the discrete equations.

| Symbol | Meaning | Unit |
|---|---|---|
| $u$ | scaled concentration, the concentration that the reference phase would have in equilibrium | amount/m³ |
| $K$ | partition coefficient of the layer against the reference phase | – |
| $D$ | diffusivity of the layer | m²/s |
| $k$ | clearance rate | 1/s |

**Finite dose.** The vehicle is the reference phase. A well-mixed film holds the amount $M$ per
area of skin and has the thickness $h(t)$:

$$C_v = \min\!\left(\frac{M}{h},\, S\right), \qquad J = k_m\,(C_v - u_\text{surface}), \qquad \frac{dM}{dt} = -J$$

with the mass transfer coefficient $k_m$ (m/s) and, optionally, the solubility $S$ of the active
in the vehicle: what exceeds it has precipitated and dissolves again as the film is depleted.
One step of implicit Euler for $M$ is solved in closed form, $J = k_m (M_\text{old}/h - u)/(1 +
\Delta t\,k_m/h)$ below the solubility and $J = k_m (S - u)$ above it. The boundary condition and
the postprocessor that keeps $M$ evaluate the same function, so what leaves the film enters the
skin exactly. A large $k_m$ gives equilibrium at the surface.

**Drying film.** The solvent evaporates at a constant rate until only the non-volatile part is
left:

$$h(t) = \max\!\left(h_0 - \frac{E}{\rho_s}\,t,\; \varphi\,h_0\right)$$

with the evaporation flux $E$ (kg/(m² s)), the density $\rho_s$ of the solvent and the
non-volatile volume fraction $\varphi$. As the film thins, $C_v$ rises and so does the flux,
until the solubility holds it. The model has no resistance inside the film and no dependence of
$E$ on its composition; the `DryingFilm` action of the specification, with a solvent that
diffuses, is not written.

**Read-outs.** With the amount per time $F$ through a boundary or into the blood,

$$Q(t) = \int_0^t F\,d\tau, \qquad t_\text{lag}(t) = t - \frac{Q(t)}{F(t)}$$

Once the flux is steady, $t_\text{lag}$ is the lag time of the experiment: $L^2/(6D)$ for a
membrane of thickness $L$ that starts empty under a constant donor.

## Classes

Every class also takes the parameters common to its system (`variable`, `block`, `boundary`, …).
`moose-rs --json` prints the full declarations.

| Class | System | What it does | Parameters |
|---|---|---|---|
| `PartitionedDiffusion` | Kernels | $(\nabla\psi, K D \nabla u)$ | `diffusivity`, `partition_coefficient` (properties or numbers; defaults are these names) |
| `PartitionedTimeDerivative` | Kernels | $(\psi, K\,\partial_t u)$ | `partition_coefficient` |
| `ClearanceSink` | Kernels | $(\psi, K k u)$ | `clearance_rate` (property or number, 1/s), `partition_coefficient` |
| `FiniteDoseBC` | BCs | $(\psi, -J)$ on the surface | `vehicle_amount` (the `VehicleFilmAmount` postprocessor), `film_thickness` (function or number, m), `mass_transfer_coefficient` (m/s), `solubility` (optional) |
| `ConcentrationAux` | AuxKernels | $c = K u$ for output | `scaled`, `partition_coefficient` |
| `DryingFilmThickness` | Functions | $h(t)$ | `initial_thickness`, `evaporation_flux`, `solvent_density`, `nonvolatile_fraction`; all required |
| `PottsGuyStratumCorneum` | Materials | declares `diffusivity` $= K_p h/K$, `partition_coefficient` $= K$, `permeability` $= K_p$ | `log_kow`, `molecular_weight` (g/mol), `log_uncertainty` (decades), `estimate` (`LOWER`, `CENTRAL`, `UPPER`), `thickness` (m), `partition_coefficient`; all required |
| `VehicleFilmAmount` | Postprocessors | $M$, the amount per area left in the film | `variable`, `initial_amount` (the dose), and the three film parameters of `FiniteDoseBC` |
| `LayerMass` | Postprocessors | $\int K u\,dV$ over its blocks | `variable`, `partition_coefficient` |
| `PermeationFlux` | Postprocessors | $\int -K D \nabla u\cdot n\,dS$ over its boundary | `variable`, `diffusivity`, `partition_coefficient` |
| `ClearanceRate` | Postprocessors | $\int K k u\,dV$ | `variable`, `clearance_rate`, `partition_coefficient` |
| `CumulativePermeation` | Postprocessors | $Q$: adds $\Delta t\,F$ every step | `flux` (a `PermeationFlux` or `ClearanceRate`) |
| `PermeationLagTime` | Postprocessors | $t - Q/F$; zero while nothing has passed; stops the run with an error when the flux is not positive or is falling (a draining finite dose has no lag time) | `flux`, `cumulative` |

Notes for use:

* `FiniteDoseBC` and `VehicleFilmAmount` must have the same `film_thickness`,
  `mass_transfer_coefficient` and `solubility`; put them into `[GlobalParams]`.
* `VehicleFilmAmount` and `CumulativePermeation` keep a history. They run on `INITIAL` and
  `TIMESTEP_END` by default and reject an `execute_on` without both.
* `CumulativePermeation` adds the rate of the end of the step. With implicit Euler, the default
  time integrator, the amounts then balance to the tolerance of the solver. With another
  integrator the balance holds to the order of that integrator only.
* `PermeationFlux` evaluates the gradient on the boundary. On a boundary with a fixed
  concentration this is one order less accurate than the solution; `ClearanceRate` and
  `VehicleFilmAmount` have no such loss.
* The Jacobians come from forward-mode differentiation of the same code as the residual
  (invariant 3); none is written by hand.

## Permeability from the correlation of Potts and Guy

$$\log_{10} K_p\,[\text{cm/s}] = -6.3 + 0.71\,\log_{10} K_\text{ow} - 0.0061\,\mathit{MW}$$

> Potts RO, Guy RH: Predicting skin permeability. *Pharmaceutical Research* 9 (1992) 663–669.

$K_p$ is the permeability coefficient of skin for a compound applied in water, $K_\text{ow}$ the
octanol–water partition coefficient and $\mathit{MW}$ the molecular weight in g/mol. The authors
fitted it to compounds with $\mathit{MW}$ from 18 to above 750 and $\log K_\text{ow}$ from −3 to
+6.

A correlation is an estimate, and invariant 10 forbids a bare number. The Rust function

```rust
mrs_mod_cosmetics::potts_guy_permeability(log_kow, molecular_weight, half_width)
    -> Result<Estimate, PottsGuyError>
```

returns an `Estimate`: the interval `lower`/`central`/`upper` in m/s and a `Provenance` (model,
publication, formula, inputs, origin of the interval). It refuses inputs outside
$18 \le \mathit{MW} \le 750$ and $-3 \le \log K_\text{ow} \le 6$, and it refuses a half-width
that is not positive and finite. **The half-width has no default.** The publication was not at
hand when this was written, and no scatter of the fit is taken over from memory; the caller
states the half-width in decades, and the provenance records that it is the caller's.

The material `PottsGuyStratumCorneum` turns the estimate into properties of a stratum corneum
of thickness $h$ and partition coefficient $K$ (against water): a membrane has $K_p = K D/h$, so
$D = K_p h/K$. `estimate` chooses the bound and has no default either; a study runs all three.
The provenance is added to the remarks of the run. $h$ and $K$ are the user's; the module has
no table of layer properties, because none was at hand with a source for every value.

