# Reactor model

!!! warning "Not confronted with experimental data"
    The reactor model is verified on analytical cases and against PHREEQC for an
    equilibrium state. It has not been compared with experimental data yet.

A [`ReactorModel`](@ref) gathers an aqueous solution at equilibrium, solids, kinetic
reactions, feeds, a withdrawal and discontinuous events. [`simulate`](@ref) integrates
it.

```julia
solids = [formula_solid(system, "Pyrite", "FeS2"; amount = 0.5, molar_volume = 23.94e-6,
              surface = MonoSize(10e-6)),
          mineral_solid(system, "Jarosite(K)")]
nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
reactions = [
    dissolution(system, solids, "Pyrite", ElectrochemicalRate(1.5e-6, ferric, ferrous; order = 0.57)),
    precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
]
reactor = ReactorModel(system, model, initial_solution; solids, reactions)
simulation = simulate(reactor, (0.0, 14 * 1440.0))

pH(aqueous_state(simulation, 1440.0))
solid_amount(simulation, "Pyrite", 1440.0)
```

Times are in the unit of the rate constants (minutes above); the package does not impose
it. A reactor can also be described in a configuration file and run with
`simulate(load_config(path), tspan)`: see [Configuration files](configuration.md).

## Solvers

| Solver | Status |
|---|---|
| `:rodas5p` (Rosenbrock) | Default, the only solver that is guaranteed: balances closed to 1e-14 up to an ionic strength of 1.6 mol/kg in the tests |
| `:fbdf` (multistep BDF) | Experimental: 2 to 4 times faster, but unreliable at high ionic strength. In one environment the balance left the criterion (1e-7) from 1.1 mol/kg and the integration became unstable at 1.6 mol/kg; the outcome of that case was not the same in another environment. It also left the balance criterion (2e-8 to 3e-8) on scenarios at moderate ionic strength, depending on the machine. The solver is not part of the test suite; the cases are kept as scripts in `benchmark/solvers/`. |

When a solution starts far above the saturation of a solid (saturation index of 6 in a
test), the first hour of the simulation concentrates all the rejected steps: 47 of 152
attempts, none afterwards and none in the same case without initial supersaturation.

## Equations

The state is `[b | n | extents | inputs | ln m | ln W]` and the system is
differential-algebraic, in mass matrix form `M du/dt = f(u, t)`:

| Block | Equation |
|---|---|
| `b`, totals of the components | `db/dt = sum_j nu_j r_j + feeds - q b` |
| Solids | `dn/dt = sum_j c_j r_j - q n` |
| Extents, inputs | cumulative extent of each reaction, net input of each element |
| `ln m`, `ln W` | speciation equations ([Speciation](speciation.md)), rows of `M` equal to zero |

The Jacobian is dense and obtained by automatic differentiation.

The differential rows of `M` are equal to one, except for the two equations written in
the unit of a biomass that is a state of the model (its growth and the extent of its
growth), which are divided by its yield ([`MultiphaseReactors.equation_weights`](@ref)). A biomass counted in
cells gives these rows entries 1e11 times those of the balances in moles: the linear
systems of the solver then took their pivots on them, and the element balance of an
element present at a few millimoles drifted by rounding up to 1e-8 in relative terms,
the tolerance of the balance check. With the weights it holds to 1e-14.

## Solids and reactive surface

| Surface model | Type | Reactive surface |
|---|---|---|
| None (precipitates) | [`NoSurface`](@ref) | none |
| Constant | [`ConstantSurface`](@ref) | `A0` |
| Spheres of one size | [`MonoSize`](@ref) | `A0 (n / n0)^(2/3)` |
| Size distribution | [`SizeDistribution`](@ref) | from the thickness consumed |

The amount `n` of each solid is the only state variable: the element balance is then a
linear combination of the state variables, which the solvers keep to rounding errors.
For a geometric model, the thickness consumed `Δl` is deduced from `n` by inverting
`V(Δl) = n V_m` (analytically for one size, numerically for a distribution), then gives
the surface `A(Δl) = -dV/dΔl`. Amounts slightly negative within the accuracy of the
integration count as zero in the surfaces. Exhaustion is detected on `(n / n0)^(1/3)`,
which decreases linearly for shrinking spheres, when `n` falls below 100 times its
absolute tolerance, the rule used for the components that vanish. The trace left then
reacts at once, so that the balance stays exact. The exhaustion is dated
`(100 abstol_n / n0)^(1/3)` too early in relative terms: 0.22 % with the default
tolerance (0.215 % expected, 0.218 % measured in the tests).

## Solid solutions

A [`SolidSolution`](@ref) is a phase with several end members, such as a jarosite with
potassium, sodium, ammonium and hydronium. Every end member keeps its own amount, one
state variable each; the phase groups them for its appearance, its disappearance and the
outputs.

```
x_e = n_e / sum(n)                      mole fraction of end member e
a_e = x_e * λ_e(x, T)                   activity in the solid (ideal mixing: λ_e = 1)
Ω_e = IAP_e / (K_e(T) * a_e)            saturation ratio of end member e
r_e = x_e * k(T) * W * (Ω_e^(1/ν) - 1)^n * f_ind
```

| Step | Rule |
|---|---|
| Appearance | When the total saturation `Ω_tot = sum(IAP_e / K_e)` exceeds `omega_critical` (event `:appearance`, named after the phase) |
| Composition of the nucleus | `x_e = (IAP_e / K_e) / Ω_tot` |
| Composition in the rate laws | `x_e = (n_e + n* x_e_nucleus) / (n_tot + n*)`, with the seed amount `n*` equal to 100 times the absolute tolerance of the solid amounts ([`smoothed_composition`](@ref)): defined when the phase is absent, equal to the actual composition once `n_tot` is much larger than `n*` |
| Growth and dissolution | Each end member at its own rate `r_e`, of either sign |
| Disappearance | When the total amount falls below the exhaustion threshold: what is left dissolves at once and the reactions stop (event `:exhaustion`) |
| Equilibrium | `IAP_e / K_e = a_e` for every end member, hence `Ω_tot = 1` for an ideal solution |

The factor `x_e` in the rate is a modelling choice. Without it every end member
dissolves at a rate that does not depend on the amount left, so a minor end member
becomes negative in an undersaturated solution (-1.7e-10 mol measured). Weighting the
dissolution only removes this defect but leaves a change of slope of the rate exactly at
the equilibrium, where the simulation stays: a test case then needed more than 20000
steps instead of 267. With the factor in both directions the rate is smooth, the solid
dissolves congruently, and it starts growing with the composition of the nucleus.

!!! warning "The path of the composition is an assumption"
    The equilibrium does not depend on the factor `x_e`; the composition of the solid
    along the path does. None of the public data sets used by the package measures the
    composition of a jarosite during its precipitation: this path cannot be verified.

!!! warning "Known limit: a new end member in an existing phase"
    In a phase that is already present, an end member that is absent starts with a
    fraction of about `n* / n_tot`. Its growth rate, weighted by that fraction, then
    depends on the numerical value of the seed amount `n*`: in the test of this limit
    (hydronium end member in an existing potassium jarosite), dividing `n*` by 100
    halves the amount formed after the same time. A new end member is therefore not
    incorporated in a physical way into an existing phase. Declare an inherited solid
    (an ore) and a new precipitate as two distinct phases, with solids of different names
    for the same mineral ([`mineral_solid`](@ref) with `name`). A rate per phase, shared
    between the end members according to the composition of the solution, is planned.

The mixing model is a subtype of [`MixingModel`](@ref): only [`IdealMixing`](@ref) is
available. The solid is homogeneous: zoned growth, where only the outer layer exchanges
with the solution, is not described. [`phase_amount`](@ref) and
[`phase_composition`](@ref) read the result, and [`total_saturation`](@ref) gives `Ω_tot`
of a solution.

## Rate laws

| Law | Type | Expression |
|---|---|---|
| Constant | [`ConstantRate`](@ref) | `R = value` |
| Mass action in solution | [`MassActionRate`](@ref) | `r = k W prod(m_i^p_i)` |
| Mass action, nominal | [`NominalMassActionRate`](@ref) | `r = k(T) W prod(C_g^p_g)` on total concentrations |
| Electrochemical | [`ElectrochemicalRate`](@ref) | `R = k(T) (a_ox / a_red)^n` |
| Electrochemical, nominal | [`NominalRatioRate`](@ref) | `R = k(T) (C_ox / C_red)^n` on total concentrations |
| Affinity (transition state theory) | [`TransitionStateRate`](@ref) | `R = k(T) prod(a_i^p_i) (1 - Ω^θ)^η` |
| Precipitation, threshold and empirical delay | [`PrecipitationRate`](@ref) | `r = k(T) W (Ω^(1/ν) - 1)^n f_ind` |
| Precipitation, nucleation and growth | [`NucleationGrowthRate`](@ref) | `dN/dt = J W`, `r = k_g(T) A_c (Ω^(1/ν) - 1)^g + n_0 J W`, with `J = A_n(T) exp(-B_n(T) / ln(Ω)^2)` |
| Generic | [`GenericRate`](@ref) | `r = s k(T) [W] prod(a_i^n_i) prod(m_i^q_i) prod(C_g^p_g) prod(c_j(t)^s_j) (1 - Ω^θ)^η`, the `c_j(t)` being concentrations imposed in time |

A law is a subtype of [`RateLaw`](@ref) with a method of [`rate`](@ref). A reaction
carried by the surface of a solid uses a rate per unit of surface; the others a total
rate.

The generic law is assembled from its factors in the configuration file, each optional:
orders on activities, on molalities and on nominal concentrations, an affinity term, a
sign. It gives the same rates as the other laws of the table (tested, the induction time
of the precipitation excepted) and stays a list of numbers that a calibration can reach.
A law that does not fit this form is written in Julia and registered under a name with
[`register_rate_law`](@ref); the configuration files then use it like the others.

### Precipitation: two laws

A solid that precipitates takes one of two laws ([`PrecipitationLaw`](@ref)).

| | Threshold and empirical delay | Nucleation and growth |
|---|---|---|
| Type, key of the configuration | [`PrecipitationRate`](@ref), `law: nucleation` | [`NucleationGrowthRate`](@ref), `law: nucleation_growth` |
| Start | When `Ω` exceeds `omega_critical`, then a factor `f_ind` that rises around a fixed delay | Crystals form at the rate `J`, which vanishes at saturation with all its derivatives: no threshold, no delay |
| Rate | Per kg of water, without surface | On the surface of the crystals present |
| States of the solid | Its amount | Its amount `n` and its number of crystals `N` |
| Seeding | Not described | `N` and `n` at the start |
| Induction time | A parameter: the same at every supersaturation, or of the classical form `t exp(B / ln(Ω)²)` on the saturation ratio at the start of the reaction, with an activation energy (`induction_barrier`, `induction_energy`) | A result, shorter when the supersaturation is higher |

The first law is empirical: a constant delay does not carry from one supersaturation to
another. Example 6 confronts both laws with curves of crystallisation of gypsum: the
second one gives how the induction time depends on the supersaturation and on
temperature but not the shape of the curves, the first one the reverse. The second one is written as follows, `W` being the mass of water and `V_m` the
molar volume of the solid:

```
Ω     = IAP / K
J     = A_n(T) exp(-B_n(T) / ln(Ω)²)                 crystals per kg of water and per unit of time
dN/dt = J W
dn/dt = k_g(T) A_c (Ω^(1/ν) - 1)^g + n_0 J W
A_c   = (36π)^(1/3) V_m^(2/3) N^(1/3) n^(2/3)        N spheres of the same size holding n mol
```

| Point | Choice |
|---|---|
| Saturation | The nucleation is written on the logarithm of the whole ratio `IAP / K`, and the growth on `Ω^(1/ν)`, as in the reviews of Reiss et al. (2021, eq. 1, 3 and 8) and of Bergwerff and van Paassen (2021, eq. 2, 3 and 9): published values of `B_n` compare directly |
| Temperature | `A_n` and `k_g` each have their activation energy. `B_n` varies as `(T_ref / T)^3` (classical nucleation theory, with a constant interfacial tension), without any parameter |
| Nuclei | A nucleus is a sphere of diameter `nucleus_size` (1 nm by default) that holds `n_0` mol. Without that term the solid would stay at zero, since its surface is zero with it. The classical theory makes the size of the nucleus vary with the supersaturation: here it is fixed. Its value hardly matters while it is small: on gypsum precipitating in a closed reactor (50 to 150 mmol/kg), the time at which 2 % of the solid has formed moves by less than 0.3 % from 0.3 to 10 nm, and by 6 % at most with 100 nm |
| Order | `g` is at least 1: below, the derivative of the rate is not bounded at saturation |
| Below saturation | The growth term is negative: the crystals shrink together, their number is constant, and the solid disappears with its crystals at the exhaustion threshold (event `:exhaustion`). It nucleates again, from no crystal, when the solution is supersaturated again |
| Withdrawals | The crystals leave with the solid, in the same proportion |
| Solver | The equation of `N` is weighted by the amount of a crystal of `reference_size` (1 µm by default): it is then in mol, like the others ([`MultiphaseReactors.equation_weights`](@ref)). A solid absent at the start is followed from its first nucleus: its absolute tolerance is that of one nucleus, so that the relative tolerance rules over the twenty orders of magnitude of its growth |

Spheres of the same size are a closure of the package: it is in neither review. At
constant supersaturation and without seeds, with `K = k_g (Ω^(1/ν) - 1)^g`,

```
n(t) = (9π/16) V_m² K³ J W t⁴        spheres of the same size (the package)
n(t) = (π/3)   V_m² K³ J W t⁴        each crystal with the size of its age
```

so the closure gives 27/16 as much solid as crystals that keep the size of their age,
with the same law in `t⁴`. Calibrated parameters absorb that factor (19 % on `k_g`).
The time at which a given amount is reached then varies as `(J K³)^(-1/4)`: it is not
proportional to `1 / J`, and a slope of the logarithm of an induction time against
`1 / ln(Ω)²` is `B_n / 4` in that regime, not `B_n`.

**What the amount of solid can identify.** With crystals of the same size the growth
term is `k_g N^(1/3) n^(2/3)` times a function of the solution, and `N` is proportional
to `A_n`. Multiplying `A_n` by `x³` and dividing `k_g` by `x` multiplies `N` by `x³` and
leaves `n(t)` unchanged, whatever the reactor, as long as the mass of the nuclei
themselves is negligible. Likewise at any temperature for `Ea_n + 3 Ea_g`. A measurement
of the amount of solid, or of the solution, therefore sees the nucleation and the growth
through `A_n k_g³` and `Ea_n + 3 Ea_g` only: one of each pair is to be fixed in a
calibration, and separating them takes a measurement of the number or of the size of the
crystals, or a seeded test, where the growth is observed alone.

**Mass of the nuclei.** That invariance holds while the solid is made by the growth of
its crystals. [`nuclei_fraction`](@ref) gives the share of the amount of a solid that is
the mass of its nuclei, `n_0 N / n`. When it is not small (a growth constant very low and
a nucleation very high), the solid is made of its nuclei, whose size is a convention:
[`simulate`](@ref) warns when the share exceeds 1 % at the end of a simulation.

[`crystal_count`](@ref) reads the number of crystals of a simulation. In a solid solution
the phase has one number of crystals, formed on its total saturation with the composition
of its nucleus, and every end member grows on the surface of the crystals of the phase at
its own rate, weighted by its mole fraction as with the other law: the equilibrium is the
same.

### Stoichiometry of a dissolution

[`dissolution`](@ref) takes, in this order:

| Order | Source | When |
|---|---|---|
| 1 | Equation written in the file (`stoichiometry`), checked for the elements and the charge | Always, if given |
| 2 | Reaction of the database | Mineral of the database without coproduct |
| 3 | Balance of the elements and of the charge on the components | If it has a single solution; otherwise an error asks for the equation |

With ferrous and ferric iron among the components the balance of a sulfide has a single
solution, in which ferric iron is the oxidant: `FeS2 + 14 Fe+3 + 8 H2O -> 15 Fe+2 + 2
SO4-2 + 16 H+`, or `FeS + 2 Fe+3 -> 3 Fe+2 + S0` with elemental sulfur as coproduct. Any
other pathway is written: an equation can be declared `open` when it takes elements
from outside the reactor (the oxygen of a gas), which are then counted as inputs, as for
[`aqueous_reaction`](@ref). Solid coproducts, such as elemental sulfur for a sulfide with
a sulfate yield below one, are given with `coproducts` (their coefficients are then
parameters of the model) or in the equation.

### Parallel pathways

A solid can dissolve by several reactions at once, each with its law, its stoichiometry
and its coproducts: they share the surface of the solid, their rates add up, and the
exhaustion of the solid stops them all. A reaction in solution can also form a solid, or
consume a solid without surface.

Sulfides soluble in acid (pyrrhotite, sphalerite, altered iron sulfides) release hydrogen
sulfide. The package has no reduced sulfur among its components yet, redox couples being
decoupled: the acid pathway is written with the oxidation of the hydrogen sulfide by
oxygen included, `FeS + 2 H+ + 1/2 O2 -> Fe+2 + S0 + H2O`, as if it were instantaneous.
The hydrogen sulfide that leaves with the gas, or that reduces ferric iron, is therefore
not described: this needs the gas phase and a sulfide component, planned together.

## Parameters and derivatives

The coefficient of a solid coproduct is a parameter of the model, not a number frozen in
its stoichiometry: `model.parameter_names` lists them and `model.parameters` holds their
nominal values. The conservation of the elements makes the stoichiometry of the reaction
linear in such a coefficient, so it is stored as a nominal stoichiometry plus one
[`StoichiometryTerm`](@ref) per parameter.

```julia
simulate(model, tspan; parameters = [0.5])            # another value, same model
using ForwardDiff
ForwardDiff.derivative(c -> simulate(model, tspan; parameters = [c]).solution.u[end], 0.72)
```

[`simulate`](@ref) accepts the dual numbers of ForwardDiff in `parameters`: the states of
the result then carry the derivatives. The speciation solved after each event is
differentiated by the implicit function theorem.

| Case | Derivative of the final state against finite differences |
|---|---|
| No event, or events at given dates (additions, withdrawals) | Agreement to 1e-5 or better (tested) |
| An event whose date depends on the state (exhaustion, appearance, freezing) between the start and the time considered | Not verified. The dates of the events carry no derivative: the term due to the shift of the date is missing |
| pH controller | Refused with an error |

A differentiated simulation needs a version of the solver compiled for its dual numbers:
20 to 30 s at the first use, for each number of derivatives and each function
differentiated. It is not part of what the package precompiles.

## Feeds, withdrawals and events

| Element | Type |
|---|---|
| Continuous feed of a reagent, a solution or a pulp, constant or piecewise constant | [`Feed`](@ref) |
| Imposed cumulative amount | [`cumulative_feed`](@ref) |
| Continuous withdrawal of the suspension | [`Outflow`](@ref) |
| Dated addition of a reagent, a pulp or a dose of solid | [`Addition`](@ref) |
| Dated withdrawal (sampling) | [`Withdrawal`](@ref) |
| pH regulation by a neutral reagent | [`Controller`](@ref) |
| Continuous pH regulation, without event | [`proportional_control`](@ref) |

Events detected during the integration: exhaustion of a solid, appearance of a
precipitate when its saturation ratio exceeds the threshold of its law, crossing of a
controller threshold. They are listed in `simulation.events`.

### How the events are applied

An event that depends on the state (exhaustion, appearance or disappearance of a solid,
freezing or release of a component, controller) has a condition, a function of the state
that crosses zero when the event occurs, and acts in one direction of crossing only. These
events are watched together; the dated ones (additions, withdrawals, changes of a feed)
are applied together.

| Situation | What happens |
|---|---|
| Several conditions cross zero at the same time | Their events are all applied at that time, each on the state left by the previous one, in the order of their declaration: solids, solid solutions, components, then the events of the model. Two controllers with the same threshold both act |
| A condition crosses zero in the direction that has no effect: the pH falls back under the threshold of an acid controller, above which a dated addition had taken it | The step stops at the crossing and the state is saved there. Nothing is modified and no event is recorded; the result is that of a run without this stop, to the tolerance of the solver |
| Two dated events at the same time | Both are applied, in the order of their declaration. The state is saved once before them and once after them |

The date of an event is the root of its condition, found to the last digit of the
floating-point numbers. That last digit depends on the machine and on the versions of the
solver packages; the step control then carries the difference to the result, within the
tolerance of the solver.

## Solids brought by a feed

A [`Feed`](@ref) or an [`Addition`](@ref) can bring solids (`solids`, built with
[`feed_solids`](@ref)): a pulp fed continuously, a dose of solid at a date. The particles
brought are intact, and they join the particles of the same solid already in the reactor.
A solid is then one population of particles that all have the same size, the size of
their mean volume. It keeps its two unknowns, its amount `n` and its relative number of
particles `N`:

```
dn/dt = F + (reactions) - q n          dN/dt = F / n_ref - q N
```

with `F` the amount of the solid fed per unit of time, `q` the rate of the withdrawal and
`n_ref` the reference amount of the solid: its initial amount, or, for a solid absent at
the start, the amount given by the keyword `reference` of [`formula_solid`](@ref) and
[`mineral_solid`](@ref) (a configuration file sets it from the feed). `N n_ref` is the
amount that the solid would hold had it not reacted: what was charged and fed, less what
was withdrawn ([`unreacted_amount`](@ref)). The thickness consumed, which the surface
model reads, follows from `n / (N n_ref)` as for a charge.

**What the single population costs.** In a stirred reactor fed continuously the particles
of a solid have different ages, hence different sizes. One population at the mean volume
has more surface than they have: the surface goes as the volume to the power 2/3, a
concave function. The conversion at steady state is therefore overestimated. For spheres
of one initial size dissolved at a constant rate per unit of surface, with `a` the
residence time over the time that consumes a particle:

| `a` | Conversion, particles of every age | One population | Bias (points) |
|---|---|---|---|
| 0.13 | 30.2 % | 30.6 % | +0.4 |
| 0.28 | 49.8 % | 51.7 % | +1.9 |
| 0.5 | 64.9 % | 68.9 % | +4.0 |
| 1 | 79.3 % | 84.9 % | +5.7 |
| 3 | 92.2 % | 96.5 % | +4.3 |

The first column is the mean of the fraction left `(1 - t / t_c)^3` over the residence
time distribution of a stirred reactor, computed by quadrature; the second is the root of
`3 a v^(2/3) + v = 1`, which the simulation reproduces (`test/reactor/test_solid_feed.jl`).
Age classes, one population per window of feeding, are not available yet.

| Case | What happens |
|---|---|
| Solid exhausted while a feed brings it | No exhaustion event: the amount stays at what the feed brings and the reactions consume |
| Solid exhausted, then fed again (a dose, a feed that starts) | Its reactions start again on the particles brought, which are intact (event `:renewal`). The particles consumed before stay counted in [`unreacted_amount`](@ref), less what the withdrawals take of them |
| Dose on a solid partly leached | One population at the mean volume of the old and of the new particles: their surfaces are not distinguished |
| Continuous withdrawal, sampling | The same fraction of every solid, in amount and in number of particles: a suspension withdrawn as it is in the reactor |

A feed cannot bring a solid with a constant surface (that of the solid present at the
start), an end member of a solid solution, or a solid that precipitates (its number of
particles is not that of the particles fed).

Several solids of a model can be made of the same mineral (field `mineral` of
[`SolidPhase`](@ref)): the jarosite of an ore and the jarosite that precipitates.
[`mineral_amount`](@ref) and [`unreacted_amount`](@ref) add them up.

## Consistency and checks

The consistency of the algebraic equations is the responsibility of the package, not of
the ODE solver. At the start and after every event, [`make_consistent!`](@ref)
recomputes the speciation with the solver of the package and checks the residual; it
throws an error above the tolerance. The check of the ODE solver is disabled, which
makes the behaviour the same for all solvers.

During the integration the algebraic equations hold to the accuracy of the solver (a
residual of about 1e-7 for a relative tolerance of 1e-6). [`aqueous_state`](@ref)
therefore recomputes the speciation from the totals by default, so that the exported
pH, potentials, saturation indices and molalities satisfy equilibrium to rounding
errors.

At the end of a simulation the element balance (content of the reactor minus net
inputs), the electroneutrality of the solution and the sign of the solid amounts are
checked against 1e-8.

## Components that vanish

When the total of a component decays towards zero (ferrous iron once a sulfide is
exhausted and an oxidation goes on), its logarithmic unknown decreases without end. The
total is then far below its absolute tolerance, but the solver still has to follow the
logarithm, which asks for a relative accuracy on an exponential decay: about 45 steps
per day in a test case, against 3.

Such a component is frozen, at constant number of unknowns:

| Step | Rule |
|---|---|
| Freeze | Total below 100 times its absolute tolerance, and nothing producing it. At that level the integrator still resolves the total to about 1 %. |
| While frozen | Total kept (the trace stays in the balances) or raised by what produces it, molalities of its species held, species left out of the activity model, reactions that consume it stopped |
| Release | A reaction, a feed or an event produces it again, or its total has risen above twice the freezing level (a continuous regulation that starts to add it): equations restored, speciation recomputed. Nothing of what was produced while frozen is lost |
| Absent at the start | A component that something can produce starts frozen with a trace of 1e-12 mol/kg; one that nothing can produce is left out of the equations |

| Test case, 14 days, Rodas5P | Steps without freezing | With freezing |
|---|---|---|
| Sulfide not exhausted | 80 | 80 |
| Sulfide exhausted | 631 | 188 |
| Sulfide exhausted, then acid added | 5645 | 223 |

## Known limits

- The particles of a solid all have the same size. A solid fed continuously is one
  population at the size of the mean volume of its particles, not a distribution of ages:
  the conversion at steady state is overestimated, by up to 6 points for spheres
  dissolved at a constant rate (see [Solids brought by a feed](@ref)). Age classes are
  not available yet.
- At a change of rate of a feed or of the withdrawal the integration stops, and the steps
  shorten on the approach of that date: the last evaluations of a step that ends there
  already see the new rate. The result stays within the tolerance of the solver; a solid
  absent until then can hold a trace of the order of that tolerance at that date.
- Solid solutions are ideal and homogeneous, and their end members share one rate
  constant.
- The precipitation law with a threshold and a delay is verified against its own
  definition (threshold, induction factor, rate), not against data.
- The law of nucleation and growth is verified on closed forms at constant
  supersaturation (growth of seeds, nucleation alone, both together) and on the
  equilibrium it reaches, not yet against data. Its prefactor `A_n` has no theoretical
  value and is calibrated; with a single test `A_n` and `k_g` are correlated; in a pulp
  the nucleation is heterogeneous and the parameters are effective. All the crystals of a
  solid have the same size: no size distribution, no agglomeration, no breakage.
- The solver is compiled when the package is precompiled, on a small model
  (`src/precompile/workload.yaml`): about one minute, at the installation and at every
  update of the package or of its dependencies. The first simulation of a model then takes
  one to two seconds more than the next ones, the time to compile the laws that this small
  model does not use. A differentiated simulation, a solver other than the default one or
  an activity model other than B-dot are compiled at their first use.

## Reference

```@docs
ReactorModel
MultiphaseReactors.ReactorModel(::ModelConfig)
simulate
Simulation
EventRecord
IntegrationFailure
aqueous_state
solid_amount
solid_amounts
mineral_amount
unreacted_amount
feed_solids
extent
phase_amount
phase_composition
total_saturation
make_consistent!
reactor_rhs!
MultiphaseReactors.equation_weights
MultiphaseReactors.production_rate
MultiphaseReactors.consumed_thickness
MultiphaseReactors.thickness
MultiphaseReactors.FREEZE_FACTOR
MultiphaseReactors.TRACE_MOLALITY
SolidPhase
mineral_solid
formula_solid
SurfaceModel
NoSurface
ConstantSurface
MonoSize
SizeDistribution
RoughSurface
relative_volume
relative_area
max_thickness
KineticReaction
StoichiometryTerm
dissolution
precipitation
aqueous_reaction
mineral_constants
SolidSolution
MixingModel
IdealMixing
ln_activity_coefficient
smoothed_composition
RateLaw
RateContext
rate
arrhenius
ConstantRate
MassActionRate
NominalMassActionRate
ElectrochemicalRate
NominalRatioRate
GenericRate
ImposedConcentration
register_rate_law
ValidityDomain
law_domains
imposed_domains
ProportionalControlRate
TransitionStateRate
PrecipitationLaw
PrecipitationRate
fast_equilibrium
NucleationGrowthRate
MultiphaseReactors.nucleation_rate
MultiphaseReactors.crystal_rates
MultiphaseReactors.crystal_surface
MultiphaseReactors.crystal_amount
crystal_count
nuclei_fraction
Feed
cumulative_feed
Outflow
ReactorEvent
Addition
Withdrawal
Controller
proportional_control
components_from_elements
MultiphaseReactors.AqueousState(::ReactorModel, ::AbstractVector{<:Real})
```
