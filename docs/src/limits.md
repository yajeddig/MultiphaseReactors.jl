# Known limits

What is implemented but not confronted with data, and what is known to be approximate,
is listed here.

| Subject | Limit |
|---|---|
| `log K(T)` | The database polynomial deviates from the tabulated values between 25 and 300 degC (median 5e-3, up to 0.26 log units at 60 degC). `logk_source: table` uses the tabulated values. See [Thermodynamic database](database.md). |
| Pressure | Constants are those of the database: 1 bar up to 100 degC, saturation pressure above. No pressure correction. |
| Gases | The constants of the XML export refer to a pressure of 1 bar. Fugacities are in bar. |
| Redox | Decoupled by default. Species listed in `redox_equilibrium` are at equilibrium with dissolved oxygen. |
| B-dot model | Used up to an ionic strength of about 1 mol/kg. Bioleaching solutions reach 0.5 to 2 mol/kg. Against a Pitzer model, the solubility of gypsum is 22 % low in sodium sulfate at 0.6 mol/kg and 35 % low at 1 mol/kg; in sulfuric acid it is within 2 % up to 0.6 mol/kg. See [Verification](verification.md). No comparison with solubility measurements yet. A simulation that goes beyond 1 mol/kg ends with a warning that gives the duration concerned; no uncertainty is attached to the saturation indices. |
| Pitzer model | Not available. The Pitzer database of PHREEQC (`pitzer.dat`) has parameters for `Fe+2` but none for `Fe+3`: a Pitzer model for ferric sulfate solutions would need another source of parameters. |
| Solid solutions | Ideal mixing only, homogeneous solid, one rate constant for all the end members. The rate of an end member is weighted by its mole fraction: the equilibrium does not depend on this choice, the composition of the solid along the path does, and no public data allows to verify it. See [Solids and surfaces](solids.md). |
| Precipitation by nucleation and growth | Crystals of a solid all have the same size: no size distribution, no agglomeration, no breakage. That closure gives 27/16 as much solid as crystals that keep the size of their age (constant supersaturation, no seeds), a factor that calibrated parameters absorb. The size of the nucleus is fixed, where the classical theory makes it vary with the supersaturation. The prefactor `A_n` has no theoretical value: it is calibrated, and it is correlated with `k_g` on a single test. In a pulp the nucleation is heterogeneous and the parameters are effective. Crystals that dissolve shrink together and disappear together. Not yet confronted with data. In a solid solution the end members keep their rate weighted by their mole fraction: the limit of a new end member in an existing phase, which depends on the seed amount `n*`, is unchanged. See [Rate laws](rate_laws.md) and [Solids and surfaces](solids.md). The amount of solid formed depends on the prefactor of the nucleation and on the growth constant through `A_n k_g³` only, and on their activation energies through `Ea_n + 3 Ea_g`: without seeds and without a measurement of the number or of the size of the crystals, the two are not separated |
| Davies model | Verified by hand calculation only. Beyond 0.5 mol/kg the error exceeds 10 %. |
| Water activity | `1 - 0.017 * sum(m)`, as in PHREEQC: a linear approximation for moderate concentrations. |
| Debye-Hueckel parameters | Linear interpolation in temperature by default, as PHREEQC. Its derivative is discontinuous at the temperatures of the table: the cubic spline (option) is the better choice once the temperature varies in time. The two differ by up to 5e-3 on `log m` at 42 degC. |
| Temperature range | 0 to 300 degC for the activity parameters and the tabulated `log K`: no extrapolation. |
| Custom solids | Defined by a formula: no equilibrium constant, so they can dissolve with a rate law but have no saturation index. |
| Biology | One biomass, one substrate reaction. Dissolved oxygen is imposed at saturation, not computed from a gas balance; the nutrients taken up by the cells are not described. No lag phase: the biomass oxidises from the start at the rate of its Monod law, and the simulated potential is too high at the start of the tests of examples 4 and 5 (70 mV over the first two days of example 5 when its two pulp densities are calibrated together). See [Biology](biology.md). |
| Redox potential by correlation | The expression of Yue et al. (2016) refers to the hydrogen electrode at 25 degC; no thermal correction is applied. Its concentration ranges are not verified. See [Observation operators and measured data](observation.md). |
| Components present as traces | Just after the start the solver is held to a growth of its step by a factor of ten per step, and non-finite trial states are turned into rejected steps: without this, about one simulation in seven of variant J of example 3 failed when its parameters were drawn across their bounds (none in 160 afterwards). The same limit on the growth of the step is applied after a component is released by the rise of its total later in a simulation (the sodium of a base in example 5: without it the integration failed just after the release). A step can still leave the species of a trace component without relation to its total (their logarithms thousands of units away, their molalities at zero): the balance of a component is checked on a scale that is never below 1e-4 mol per kg of water, a trace of 1e-12 mol is invisible to it, and the next steps are then singular. After every step the species of each component that can be frozen are compared with its total, and recomputed from the totals when they hold less than half of it or more than twice (`restore_species!`). Such a repair modifies the state outside the solver: the result of a simulation gives their number (`repairs`). None occurs in the scripts of examples 2 to 7. The case that asked for it is one trial of example 7 with age classes, which stopped ("Unstable") in one setting of tolerance and of linear algebra kernel out of about eighty. |
| Affinity law above saturation | `tst` is a precipitation above saturation, with a rate that grows as the saturation ratio without bound; a constant measured in dissolution says nothing of it. `dissolution_only: true` sets the rate to zero there, so that the solid is not a sink. |
| Reduced sulfur | No sulfide component: redox couples are decoupled and the hydrogen sulfide released by the sulfides soluble in acid is taken as oxidised at once by oxygen (`FeS + 2 H+ + 1/2 O2 -> Fe+2 + S0 + H2O`). Its departure with the gas and its reaction with ferric iron are not described. A sulfide component with the gas phase is planned. |
| Added aqueous species | A species added with `extra_species` has a constant and an enthalpy only (van 't Hoff equation), and a default ion size for the activity model. |
| Calibration | Local method (Levenberg-Marquardt): the objective of example 3 has several local minima, found by [`multistart`](@ref); a global minimum is not guaranteed. The confidence intervals of the calibration come from the linearised model; the likelihood profiles are the reference. See [Calibration and sensitivity](calibration.md). |
| Derivatives for the calibration | Automatic differentiation only for the coefficients of the stoichiometry, without pH controller and without event whose date depends on the state. Rate constants are differentiated by finite differences, whose noise is that of the solver tolerance. |
| Weights of the observations | For digitized figures the uncertainty is the reading error of the figure, with a floor where one is known (10 mV on a potential). The analytical error of the measurements is not known: the absolute value of the objective, and the information criteria computed from it, compare models between themselves and are not a test of goodness of fit. |
| Solvers | `:rodas5p` is the only solver that is guaranteed. `:fbdf` is experimental: on a reactor case at high ionic strength (`benchmark/solvers/fbdf_high_ionic_strength.jl`) it failed in one environment (balance out of criterion at 1.1 mol/kg, instability at 1.6 mol/kg), and its outcome was not the same in another. On a reactor with a dose at the date at which a feed starts, while a component is frozen, its element balance is 8e-8 at a tolerance of 1e-6, above the criterion of 1e-8 (5e-10 before the solver was told of every modification of the state at a date; `:rodas5p` holds 5e-16 in both cases). It is not part of the test suite (`benchmark/solvers/`). |
| Events | Events whose conditions cross zero at the same time are applied together, in the order of their declaration. A condition that crosses zero in the direction that has no effect stops the step and saves the state there, without modifying it. Two dated events at the same time give one saved state before them and one after. The date of an event is found to the last digit, which depends on the machine and on the versions of the solver packages: results can differ within the tolerance of the solver. See [Feeds and events](feeds.md). |
| Simulations side by side | The linear systems of the solver are factorised by a routine written in Julia, on one thread, whatever the number of unknowns. Left to the solver packages the choice changed above 256 unknowns, to the MKL library where the machine has it: its threads wait actively, one simulation of 258 unknowns used 2.7 cores for the speed of one, and three of them side by side on four cores took 470 s each instead of 12 s. The routine in Julia costs 5 to 8 % more per step than MKL on one thread between 258 and 546 unknowns. The package changes no global setting (number of threads of a library, environment variable) |
| Reproducibility | A simulation gives the same result, bit for bit, whatever ran before in the session (tested). From one environment to another its last digits can differ, for three known reasons: the machine, through the kernel of the linear algebra library that its processor selects; the versions of the solver packages; the optimisation level of the compiler (`-O1` and the default level do not add numbers in the same order). The step control carries such a difference to the results, within the tolerance of the solver: the stored objectives of the examples move by a few 1e-5 in relative from one kernel to another, and the date of an event of a sensitive case by 4e-7 from one optimisation level to the other. Numbers of steps and of saved points differ too. |
| Compilation | The package precompiles the solver on a small model: about one minute at the installation and at every update. A differentiated simulation (20 to 30 s for each number of derivatives and each function differentiated), a solver other than the default one or an activity model other than B-dot are compiled at their first use. |
| Solids in a continuous reactor | The particles of a solid all have the same size. A solid fed continuously is one population at the size of the mean volume of its particles, where a stirred reactor holds particles of every age: the conversion at steady state is overestimated, by 0.4 point at a conversion of 30 %, 2 points at 50 % and up to 6 points near 80 % (spheres of one size dissolved at a constant rate per unit of surface). Age classes (`cohorts`) follow the particles by window of feeding and bring this error under 0.1 point with eight classes, at a cost: on example 7, 258 unknowns instead of 158 and 41 s per trial instead of 3 s. What has left the classes is again one population. A solid that precipitates, an end member of a solid solution and a solid with a constant surface cannot be fed. See [Feeds and events](feeds.md). |
| Override of `log K` | In mode `relative_to`, a species takes the temperature dependence of its reference: the enthalpies of reaction are assumed equal, which is an approximation. |

## Jarosite end members

The database gives `log K = +6.74` for Na-jarosite (reference 93sto), far from the other
end members and from the other databases. Values at 25 degC for the reaction
`XFe3(SO4)2(OH)6 + 6 H+ = X+ + 3 Fe+3 + 2 SO4-2 + 6 H2O` (5 H+ and 7 H2O for the hydronium
end member; NH4+ as a component):

| Source | K | Na | H3O | NH4 | Na - K |
|---|---|---|---|---|---|
| Thermoddem (XML 2026 and PHREEQC file 2020) | -10.99 | +6.74 | -5.14 | -9.78 | +17.7 |
| `wateq4f.dat` | -9.21 | -5.28 | -5.39 | | +3.93 |
| `llnl.dat` | -9.37 | -5.45 | | | +3.92 |
| `minteq.v4.dat` | -14.8 | -11.2 | -12.1 | | +3.6 |
| Gaboreau and Vieillard (2004), Table 2 | -12.50 | -8.56 | -8.67 | -9.76 | +3.94 |

The absolute values differ between sources because they rest on different data for
`Fe+3`. The differences between end members do not: `Fe+3` cancels out. They agree
between Gaboreau and Vieillard and `wateq4f.dat` to 0.01, and they are what sets the
composition of a solid solution.

The set to use for the solid solution is therefore anchored on the K end member of
Thermoddem, the others following from the differences of Gaboreau and Vieillard:
K -10.99, Na -7.05, H3O -7.16, NH4 -8.25. It is declared with `logk_overrides` in mode
`relative_to: Jarosite(K)`, so that the differences stay constant with temperature.
With a simple shift, each end member would keep its own enthalpy of reaction from the
database (Na -247.9 kJ/mol, K -103.2 kJ/mol) and the difference Na - K would fall by more
than 2 units at 55 degC. Equal enthalpies between end members are an assumption. The raw
database values remain available (`database_value` of each override) for sensitivity
studies. These values are not applied by default: no configuration of the repository
uses them yet.

Gaboreau S., Vieillard P. (2004). Prediction of Gibbs free energies of formation of
minerals of the alunite supergroup. Geochimica et Cosmochimica Acta 68, 3307-3316.
