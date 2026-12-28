# Feeds and events

Part of the [Reactor model](reactor.md).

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

## How the events are applied

An event that depends on the state (exhaustion, appearance or disappearance of a solid,
freezing or release of a component, controller) has a condition, a function of the state
that crosses zero when the event occurs, and acts in one direction of crossing only. These
events are watched together; the dated ones (additions, withdrawals, changes of a feed)
are applied together.

| Situation | What happens |
|---|---|
| Several conditions cross zero at the same time | Their events are all applied at that time, each on the state left by the previous one, in the order of their declaration: solids, solid solutions, components, then the events of the model. Two controllers with the same threshold both act |
| A condition crosses zero in the direction that has no effect: the pH falls back under the threshold of an acid controller, above which a dated addition had taken it | The step stops at the crossing and the state is saved there. Nothing is modified and no event is recorded; the result is that of a run without this stop, to the tolerance of the solver |
| Two dated events at the same time | Both are applied, in the order of their declaration, after the change of rate of a feed or of the withdrawal that falls at that time. The state is saved once before them and once after them, and the solver is told once whether the state was modified |
| A feed or the withdrawal changes its rate | The rates in force are held by the state of the simulation, and an event changes them at the date. The step that ends at the date is computed with the rates of the period that ends: the solver does not see the change before it happens |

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
[Age classes](@ref), one population per window of feeding, remove most of this bias, at
a cost in unknowns and in steps.

| Case | What happens |
|---|---|
| Solid exhausted while a feed brings it | No exhaustion event: the amount stays at what the feed brings and the reactions consume |
| Solid exhausted, then fed again (a dose, a feed that starts) | Its reactions start again on the particles brought, which are intact (event `:renewal`). The particles consumed before stay counted in [`unreacted_amount`](@ref), less what the withdrawals take of them |
| Dose on a solid partly leached | One population at the mean volume of the old and of the new particles: their surfaces are not distinguished (with [Age classes](@ref), the dose is a population of its own) |
| Continuous withdrawal, sampling | The same fraction of every solid, in amount and in number of particles: a suspension withdrawn as it is in the reactor |

A feed cannot bring a solid with a constant surface (that of the solid present at the
start), an end member of a solid solution, or a solid that precipitates (its number of
particles is not that of the particles fed).

Several solids of a model can be made of the same mineral (field `mineral` of
[`SolidPhase`](@ref)): the jarosite of an ore and the jarosite that precipitates.
[`mineral_amount`](@ref) and [`unreacted_amount`](@ref) add them up.

## Age classes

A solid that a feed or an addition brings can be given age classes: its particles are
followed by the window of time in which they came, each window with its own size,
instead of joining one population. [`AgeClasses`](@ref) gives the number of classes and
the length of a window for one solid, through the keyword `cohorts` of
[`ReactorModel`](@ref) (in a configuration file, the key `cohorts` of the feed):

```julia
model = ReactorModel(system, activity, initial; solids, reactions, feeds, outflow,
    cohorts = ["Pyrite" => AgeClasses(8, 0.33)])
```

The classes form a ring, and the solid itself holds what is outside the ring:

```
feed --> | class that receives |        one class per window,
         | class of the window before |  `count` classes in the ring
         | ...                 |
         | oldest class        | -- end of a window --> the solid itself:
                                                        charge of the start, and
                                                        particles that left the ring
```

During a window, what is brought goes to one class. At the end of the window the oldest
class leaves the ring: what it still holds, amount and number of particles, joins the
particles of the solid itself, and that class receives during the window that starts.
The particles of a window therefore keep their own size for `count - 1` windows after
their own, then join one population at the size of its mean volume, as without age
classes. Without `cohorts`, or with one class in a configuration file, a model is the
one of the section above, unknown for unknown.

**What a class is.** A solid of the same mineral, named `"<solid>, age class <k>"`, with
the same surface model and the same reference amount, and a copy of every reaction that
consumes the solid, named `"<reaction>, age class <k>"`, with the same law and the same
parameters: a calibration parameter of the reaction acts on all its copies, and the list
of the parameters does not change. Classes and copies come after the solids and the
reactions given: no index changes. The unknowns added are, per class, its amount, its
number of particles and the extent of each copy; and, per solid, the number of its
particles that were consumed, which keeps [`unreacted_amount`](@ref) exact.

**The windows.** They start at the first time at which a feed or an addition can bring
the solid, or with the simulation when it starts later. The classes do not turn at the
end of a window during which nothing was brought, and they turn a last time at the end
of the window in which the last supply falls: from then on every class goes on alone. A
dose given at the end of a window goes to the class of the window that starts. Each date
at which classes turn stops the integration; the dates of two solids whose windows are
multiples of one another are the same dates.

| Read by name | What is given |
|---|---|
| [`solid_amount`](@ref), [`SolidAmount`](@ref), [`SolidConversion`](@ref), [`ResidueYield`](@ref) with `solids` | The solid as a whole, its classes included |
| [`solid_amounts`](@ref) | Every solid of the model: the classes one by one, and for the solid itself what is outside the classes |
| [`extent`](@ref) | The reaction and its copies together; a copy by its own name |
| [`mineral_amount`](@ref), [`unreacted_amount`](@ref) | The mineral: the classes are solids of that mineral |
| [`tail_share`](@ref) | The share of the solid that is outside the classes |

The exhaustion of a class is not recorded: its particles leave it and stay counted. The
solid has one `:exhaustion` event, when none of its classes holds a particle any more,
and one `:renewal` event when it is brought again after that. A class is taken as
exhausted when its particles hold 1e-4 of what they held intact, their size then at 5 %
of what it was: what is left reacts at once. The class that is the last of its solid to
hold particles is followed down to the threshold of the other solids, so that the
exhaustion of the solid is dated as that of a solid without classes.

**What the classes cost in accuracy.** Same case as the table of the section above
(spheres dissolved at a constant rate per unit of surface, `t_c` the time that consumes
a particle), with a ring that covers `t_c`: a window of `t_c / (count - 1)`. Error on the
conversion at steady state against the quadrature, in points, the largest over one
window:

| Classes | Window over `t_c` | `a` = 0.28 (49.8 %) | `a` = 1 (79.3 %) |
|---|---|---|---|
| One population | | 1.95 | 5.66 |
| 2 | 1 | 1.41 | 1.89 |
| 4 | 1/3 | 0.27 | 0.24 |
| 8 | 1/7 | 0.059 | 0.048 |
| 16 | 1/15 | 0.014 | 0.011 |

The error goes as the square of the window, and the conversion stays overestimated. The
test (`test/reactor/test_age_classes.jl`) holds 0.25 point at eight classes, a threshold
written before the first simulation with age classes.

**Choosing the classes.** The ring should cover the time that consumes a particle:
`(count - 1) * window` at least `t_c`, with a window well below `t_c`. A window longer
than `t_c` leaves each class as a population of mixed ages, and the bias of the single
population comes back within the class. For a slow solid, whose particles are withdrawn
long before they are consumed, the ring covers a few residence times instead, and
[`tail_share`](@ref) tells whether it is long enough: a large share for a solid fed for
long means that particles leave the ring unconsumed. A solid whose conversion per
residence time is low has little to gain (0.4 point at a conversion of 30 %, table
above): it can stay one population.

**What the classes cost in time.** The Jacobian is dense, and the solver follows each
class that empties: a turn of the classes costs one or two steps, a class that empties
five to six. On the mini-pilot of example 7 (eight classes for four minerals, 123
dates at which classes turn, three classes that empty per window): 258 unknowns instead
of 158, 3932 accepted steps instead of 960, and 41 s per trial instead of 3 s; 24 steps
per window. See `examples/07_makinen_minipilot/README.md` for what the classes change
there, mineral by mineral, and for a reduced setting.

Age classes are refused for a solid that no feed and no addition brings, for a solid
whose surface model does not follow the size of its particles, and for a solid whose
amount as a whole enters the law of a reaction that consumes it
([`BiomassSolidRate`](@ref)).

| Limit | Consequence |
|---|---|
| The charge of the start is in the solid itself, outside the classes | [`tail_share`](@ref) starts at one for a reactor charged, and falls as the charge is consumed or withdrawn |
| What is outside the classes is one population | Particles that leave the ring unconsumed join it at the size of the mean volume |
| One size per window | Within a class the particles of a window share one size: the error of the table above |

## Reference

```@docs
mineral_amount
unreacted_amount
feed_solids
AgeClasses
tail_share
Feed
cumulative_feed
Outflow
ReactorEvent
Addition
Withdrawal
Controller
proportional_control
```
