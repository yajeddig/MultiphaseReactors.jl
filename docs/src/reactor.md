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

The parts of the model have their own pages:

| Page | Content |
|---|---|
| [Solids and surfaces](solids.md) | Surface models, solid solutions |
| [Rate laws](rate_laws.md) | Laws, the two laws of precipitation, stoichiometry of a dissolution, parallel pathways |
| [Feeds and events](feeds.md) | Feeds, withdrawals, how the events are applied, solids brought by a feed |

## Solvers

| Solver | Status |
|---|---|
| `:rodas5p` (Rosenbrock) | Default, the only solver that is guaranteed: balances closed to 1e-14 up to an ionic strength of 1.6 mol/kg in the tests |
| `:fbdf` (multistep BDF) | Experimental: 2 to 4 times faster, but unreliable at high ionic strength. In one environment the balance left the criterion (1e-7) from 1.1 mol/kg and the integration became unstable at 1.6 mol/kg; the outcome of that case was not the same in another environment. It also left the balance criterion (2e-8 to 3e-8) on scenarios at moderate ionic strength, depending on the machine, and on a dose at the date at which a feed starts (8e-8). The solver is not part of the test suite; the cases are kept as scripts in `benchmark/solvers/`. |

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
  dissolved at a constant rate (see [Solids brought by a feed](@ref)). [Age classes](@ref)
  follow the particles by window of feeding, at a cost in unknowns and in steps.
- At a change of rate of a feed or of the withdrawal the integration stops, and the state
  is saved there before and after the change. The rates in force are held by the state
  of the simulation and changed by an event at the date: the step that ends there is
  computed with the rates of the period that ends, and a solid absent until then holds
  nothing at that date. [`reactor_rhs!`](@ref) reads these rates, not the time.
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
extent
make_consistent!
reactor_rhs!
MultiphaseReactors.equation_weights
MultiphaseReactors.production_rate
MultiphaseReactors.FREEZE_FACTOR
MultiphaseReactors.TRACE_MOLALITY
components_from_elements
MultiphaseReactors.AqueousState(::ReactorModel, ::AbstractVector{<:Real})
```
