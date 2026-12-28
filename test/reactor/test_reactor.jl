# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Times are in minutes in these tests: the unit of the rate constants.

# What the effects of the dated events use of the integrator of the solver: the time, the
# state, and whether the state was modified.
mutable struct DatedStub
    t::Float64
    u::Vector{Float64}
    modified::Bool
end
MultiphaseReactors.mark_modified!(stub::DatedStub, modified::Bool) = (stub.modified = modified; nothing)

@testset verbose = true "Reactor model" begin
    T = 315.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"];
        minerals = ["Jarosite(K)"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    names = species_names(aqueous_species(system))
    index(name) = findfirst(==(name), names)
    solution(recipe; target = 1.8) = speciate(SpeciationProblem(system, model,
        solution_recipe(system; recipe, pH = target, adjust_with = "H2SO4"); temperature = T))
    base = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02, "Na2SO4" => 0.01)
    pyrite(amount; surface = MonoSize(10e-6)) = formula_solid(system, "Pyrite", "FeS2";
        amount, molar_volume = 23.94e-6, surface)

    @testset "stoichiometry of reactions" begin
        solids = [pyrite(1.0), formula_solid(system, "Sulfur", "S")]
        law = ConstantRate(1e-9)
        # FeS2 + 14 Fe+3 + 8 H2O -> 15 Fe+2 + 2 SO4-2 + 16 H+
        full = dissolution(system, solids, "Pyrite", law)
        @test full.components == [-8.0, 16.0, 2.0, 15.0, -14.0, 0.0, 0.0]
        @test full.carrier == 1
        # Sulfate yield 0.64: Fe+3 2 + 12 β, Fe+2 3 + 12 β, sulfur 2 (1 - β).
        β = 0.64
        partial = dissolution(system, solids, "Pyrite", law; coproducts = ["Sulfur" => 2 * (1 - β)])
        @test partial.components ≈ [-8β, 16β, 2β, 3 + 12β, -(2 + 12β), 0.0, 0.0]
        @test partial.solids == [1 => -1.0, 2 => 2 * (1 - β)]
        # An open reaction declares what comes from outside; a closed one must balance.
        stoichiometry = Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0, "H2O" => 0.5)
        open_reaction = aqueous_reaction(system, "oxidation", stoichiometry, law; open = true)
        oxygen = findfirst(==("O"), system.elements)
        @test open_reaction.open_elements[oxygen] ≈ 0.5
        @test count(!iszero, open_reaction.open_elements) == 1
        @test_throws ArgumentError aqueous_reaction(system, "oxidation", stoichiometry, law)
        @test_throws ArgumentError aqueous_reaction(system, "charged", Dict("Fe+2" => -1.0, "Fe+3" => 1.0), law; open = true)
        @test_throws ArgumentError dissolution(system, solids, "Galena", law)
    end

    @testset "dissolution at constant rate, mono-size surface" begin
        # R_s constant: the thickness grows linearly, n = n0 (1 - 2 V_m R_s t / d)^3.
        # The amount is small enough for the ferric iron of the solution to oxidise it all.
        rate_value, diameter, molar_volume, amount = 2e-9, 10e-6, 23.94e-6, 0.001
        solids = [pyrite(amount)]
        reactor = ReactorModel(system, model, solution(base); solids,
            reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))])
        exhaustion = diameter / 2 / (molar_volume * rate_value)
        simulation = simulate(reactor, (0.0, 0.6 * exhaustion))
        for fraction in (0.1, 0.3, 0.6)
            t = fraction * exhaustion
            expected = amount * (1 - fraction)^3
            # Ten times the relative tolerance of the solver: the global error is not
            # bounded by the tolerance of one step.
            @test solid_amount(simulation, "Pyrite", t) ≈ expected rtol = 1e-5
            @test extent(simulation, "dissolution of Pyrite", t) ≈ amount - expected rtol = 1e-5
            # The thickness deduced from the amount grows linearly in time.
            @test MultiphaseReactors.consumed_thickness(solids[1], expected, 1.0) ≈
                  fraction * diameter / 2 rtol = 1e-9
        end
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8

        # Past the exhaustion time. The event is detected on (n/n0)^(1/3), which decreases
        # linearly, when n falls below 100 times its absolute tolerance: the date is
        # early by (100 * abstol_n / n0)^(1/3) in relative terms.
        longer = simulate(reactor, (0.0, 1.5 * exhaustion))
        event = only(e for e in longer.events if e.kind == :exhaustion)
        @test event.name == "Pyrite"
        expected_gap = cbrt(100 * 1e-10)              # abstol_n = 1e-10 * n0
        gap = 1 - event.time / exhaustion
        println(REPORT, "\nExhaustion date: ", round(100 * gap; digits = 4), " % early (expected ",
            round(100 * expected_gap; digits = 4), " %)")
        @test gap ≈ expected_gap rtol = 0.02
        @test solid_amount(longer, "Pyrite", 1.5 * exhaustion) == 0.0
        @test longer.element_error < 1e-8
    end

    @testset "continuous reactor, inert tracer" begin
        # Sodium takes part in no reaction: C(t) = C0 exp(-t / τ) under a withdrawal
        # compensated by a feed of water.
        τ = 500.0
        initial = solution(base)
        water = zeros(length(system.components))
        water[system.solvent] = 1.0
        reactor = ReactorModel(system, model, initial; outflow = Outflow(1 / τ),
            feeds = [Feed(water, initial.totals[system.solvent] / τ)])
        simulation = simulate(reactor, (0.0, 3τ); reltol = 1e-10, abstol = 1e-12)
        sodium = findfirst(==("Na+"), species_names(system.components))
        for t in (0.5τ, τ, 3τ)
            state = aqueous_state(simulation, t)
            @test state.totals[sodium] ≈ initial.totals[sodium] * exp(-t / τ) rtol = 1e-8
        end
        @test simulation.element_error < 1e-8
    end

    @testset "coupled system: balances close, events" begin
        function coupled(; events = ReactorEvent[], amount = 0.5, k = 1.5e-6)
            solids = [pyrite(amount), mineral_solid(system, "Jarosite(K)")]
            nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
            reactions = [
                dissolution(system, solids, "Pyrite",
                    ElectrochemicalRate(k, index("Fe+3"), index("Fe+2"); order = 0.57)),
                aqueous_reaction(system, "oxidation", Dict("Fe+2" => -1.0, "H+" => -1.0,
                        "Fe+3" => 1.0, "H2O" => 0.5), MassActionRate(2e-3, [index("Fe+2") => 1.0]);
                    open = true),
                precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
            ]
            return ReactorModel(system, model, solution(base); solids, reactions, events)
        end
        duration = 14 * 1440.0
        acid = formula_components(system, "H2SO4")
        scenarios = (coupled(), coupled(; events = [Addition(5 * 1440.0, acid, 0.05; name = "acid"),
            Withdrawal(8 * 1440.0, 0.1; name = "sample")]))
        # Only the guaranteed solver is tested. The experimental multistep solver agrees
        # with it on these scenarios in some environments and leaves the balance
        # criterion in others: see benchmark/solvers/fbdf_against_rodas5p.jl.
        for reactor in scenarios
            simulation = simulate(reactor, (0.0, duration))
            @test simulation.element_error < 1e-8
            @test simulation.charge_error < 1e-8
            @test all(>=(0), solid_amounts(simulation, duration))
            # Within the domain of the activity model: nothing to report.
            @test simulation.ionic_strength < max_ionic_strength(model)
            @test simulation.time_outside_domain == 0
        end

        # Events: dates, consistency of the state after each one, effect on the solution.
        simulation = simulate(scenarios[2], (0.0, duration))
        kinds = [(e.kind, e.name, e.time) for e in simulation.events]
        @test kinds == [(:appearance, "Jarosite(K)", 0.0), (:addition, "acid", 5 * 1440.0),
            (:withdrawal, "sample", 8 * 1440.0)]
        before, after = aqueous_state(simulation, 5 * 1440.0 - 1), aqueous_state(simulation, 5 * 1440.0 + 1)
        @test pH(after) < pH(before) - 0.1
        # Exported states are recomputed from the totals: equilibrium holds to rounding
        # errors. The states of the integration hold it to the accuracy of the solver
        # (about 1e-7 for a relative tolerance of 1e-6).
        @test after.residual < 1e-10
        raw = aqueous_state(simulation, 6 * 1440.0; recompute = false)
        exported = aqueous_state(simulation, 6 * 1440.0)
        @test 1e-12 < raw.residual < 1e-5
        @test pH(raw) ≈ pH(exported) atol = 1e-5
        @test raw.molalities ≈ exported.molalities rtol = 1e-4
        @test maximum(AqueousState(scenarios[2], u).residual for u in simulation.solution.u) < 1e-6
        before, after = aqueous_state(simulation, 8 * 1440.0 - 1), aqueous_state(simulation, 8 * 1440.0 + 1)
        @test after.water_mass ≈ 0.9 * before.water_mass rtol = 1e-3
        @test pH(after) ≈ pH(before) atol = 1e-3                 # intensive quantities unchanged
        @test solid_amount(simulation, "Pyrite", 8 * 1440.0 + 1) ≈
              0.9 * solid_amount(simulation, "Pyrite", 8 * 1440.0 - 1) rtol = 1e-3
    end

    @testset "pH controller" begin
        # A base added continuously raises the pH; the controller adds acid at 2.0 to
        # come back to 1.6.
        acid = formula_components(system, "H2SO4")
        base_reagent = formula_components(system, "NaOH")
        reactor = ReactorModel(system, model, solution(base); feeds = [Feed(base_reagent, 2e-5)],
            events = [Controller(acid; threshold = 2.0, target = 1.6, name = "acid control")])
        simulation = simulate(reactor, (0.0, 6000.0))
        controls = [e for e in simulation.events if e.kind == :control]
        @test length(controls) >= 2
        @test all(e -> e.value > 0, controls)
        for event in controls
            @test pH(aqueous_state(simulation, event.time - 1e-6)) ≈ 2.0 atol = 1e-3
            @test pH(aqueous_state(simulation, event.time + 1e-6)) ≈ 1.6 atol = 1e-3
        end
        @test maximum(pH(AqueousState(reactor, u)) for u in simulation.solution.u) < 2.0 + 1e-5
        @test simulation.element_error < 1e-8
        @test_throws ArgumentError Controller(acid; threshold = 2.0, target = 2.5)
    end

    @testset "components that vanish are frozen" begin
        # Once pyrite is exhausted, ferrous iron is oxidised and its total decays
        # towards zero. Without freezing, its logarithm decreases without end and the
        # solver follows it: 631 and 5645 steps were needed for the last two cases.
        function vanishing(; amount, k, oxidation, events = ReactorEvent[])
            solids = [pyrite(amount), mineral_solid(system, "Jarosite(K)")]
            nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
            reactions = [
                dissolution(system, solids, "Pyrite",
                    ElectrochemicalRate(k, index("Fe+3"), index("Fe+2"); order = 0.57)),
                aqueous_reaction(system, "oxidation", Dict("Fe+2" => -1.0, "H+" => -1.0,
                        "Fe+3" => 1.0, "H2O" => 0.5), MassActionRate(oxidation, [index("Fe+2") => 1.0]);
                    open = true),
                precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
            ]
            return ReactorModel(system, model, solution(base); solids, reactions, events)
        end
        acid = formula_components(system, "H2SO4")
        duration = 14 * 1440.0
        ferrous = findfirst(==("Fe+2"), species_names(system.components))
        cases = (
            ("no exhaustion", vanishing(; amount = 0.5, k = 1.5e-6, oxidation = 2e-3), 120, false),
            ("exhaustion", vanishing(; amount = 0.001, k = 2e-4, oxidation = 1e-2), 300, true),
            # Same components, solids, reactions and event types as the coupled scenarios
            # above.
            ("exhaustion and acid", vanishing(; amount = 0.001, k = 2e-4, oxidation = 1e-2,
                    events = [Addition(5 * 1440.0, acid, 0.05; name = "acid"),
                        Withdrawal(8 * 1440.0, 0.1; name = "sample")]), 350, true),
        )
        println(REPORT, "\nFrozen components: steps accepted / rejected over 14 days")
        # Only the guaranteed solver is tested: the experimental multistep solver leaves
        # the balance criterion on the exhaustion cases (3e-8).
        for (label, reactor, limit, freezes) in cases
            simulation = simulate(reactor, (0.0, duration))
            println(REPORT, "  ", rpad(label, 22), simulation.solution.stats.naccept, " / ",
                simulation.solution.stats.nreject)
            @test simulation.solution.stats.naccept < limit
            @test simulation.element_error < 1e-8
            @test simulation.charge_error < 1e-8
            # Steps probed outside the domain of the model were rejected: every saved
            # state is finite.
            @test all(u -> all(isfinite, u), simulation.solution.u)
            kinds = [(e.kind, e.name) for e in simulation.events]
            @test ((:freeze, "Fe+2") in kinds) == freezes
            a = aqueous_state(simulation, duration)
            if freezes
                # The trace stays in the balances, at the level where it was frozen:
                # 100 times the absolute tolerance of that total.
                @test 0 < a.totals[ferrous] <= 100 * 1e-10 * 0.01 * 1.001
                freeze = only(e for e in simulation.events if e.kind == :freeze)
                exhaustion = only(e for e in simulation.events if e.kind == :exhaustion)
                @test freeze.time > exhaustion.time
            end
        end
    end

    @testset "component absent at the start, then produced" begin
        # Cobalt is in the sulfide, not in the solution: it starts frozen with a trace
        # and is released as soon as the dissolution produces it.
        cobalt_system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "Co+2"];
            solvent = "H2O")
        cobalt_model = activity_model(:bdot, DB, cobalt_system)
        species = species_names(aqueous_species(cobalt_system))
        position(name) = findfirst(==(name), species)
        initial = speciate(SpeciationProblem(cobalt_system, cobalt_model,
            solution_recipe(cobalt_system; recipe = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02),
                pH = 1.8, adjust_with = "H2SO4"); temperature = T))
        cobalt = findfirst(==("Co+2"), species_names(cobalt_system.components))
        @test initial.totals[cobalt] == 0.0
        solids = [formula_solid(cobalt_system, "Pyrite_Co", "Fe0.985Co0.015S2"; amount = 0.5,
            molar_volume = 23.94e-6, surface = MonoSize(10e-6))]
        reactor = ReactorModel(cobalt_system, cobalt_model, initial; solids,
            reactions = [dissolution(cobalt_system, solids, "Pyrite_Co",
                ElectrochemicalRate(1.5e-6, position("Fe+3"), position("Fe+2"); order = 0.57))])
        @test reactor.initially_frozen[cobalt]
        @test reactor.initial[cobalt] ≈ 1e-12 * initial.water_mass
        @test count(reactor.initially_frozen) == 1

        duration = 3 * 1440.0
        simulation = simulate(reactor, (0.0, duration))
        release = only(e for e in simulation.events if e.kind == :release)
        @test release.name == "Co+2" && release.time == 0.0
        dissolved = 0.5 - solid_amount(simulation, "Pyrite_Co", duration)
        @test dissolved > 1e-4
        state = aqueous_state(simulation, duration)
        @test state.totals[cobalt] ≈ 0.015 * dissolved + 1e-12 * initial.water_mass rtol = 1e-6
        @test molality(state, "Co+2") > 0
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8

        # Without anything to produce it, an absent component is left out of the equations.
        idle = ReactorModel(cobalt_system, cobalt_model, initial)
        @test !any(idle.initially_frozen)
        @test idle.aqueous_position[cobalt] == 0
    end

    @testset "species of a trace component lost by a step" begin
        # One linearised stage of the solver can send the logarithms of the species of a
        # component present as a trace thousands of units away, without the error estimate
        # seeing it (observed on example 7: sodium at 7e-12 mol, logarithms at -14 325).
        # The balance of the component then no longer depends on its unknowns, and the
        # matrices of the next steps are singular. Such a state is repaired after the step.
        cobalt_system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "Co+2"];
            solvent = "H2O")
        cobalt_model = activity_model(:bdot, DB, cobalt_system)
        species = species_names(aqueous_species(cobalt_system))
        initial = speciate(SpeciationProblem(cobalt_system, cobalt_model,
            solution_recipe(cobalt_system; recipe = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02),
                pH = 1.8, adjust_with = "H2SO4"); temperature = T))
        cobalt = findfirst(==("Co+2"), species_names(cobalt_system.components))
        solids = [formula_solid(cobalt_system, "Pyrite_Co", "Fe0.985Co0.015S2"; amount = 0.5,
            molar_volume = 23.94e-6, surface = MonoSize(10e-6))]
        reactor = ReactorModel(cobalt_system, cobalt_model, initial; solids,
            reactions = [dissolution(cobalt_system, solids, "Pyrite_Co",
                ElectrochemicalRate(1.5e-6, findfirst(==("Fe+3"), species), findfirst(==("Fe+2"), species); order = 0.57))])
        L = reactor.layout
        components = MultiphaseReactors.freezable_components(reactor)
        @test cobalt in components
        # H+ can be produced by a species: its total does not measure what its species hold.
        @test !(findfirst(==("H+"), species_names(cobalt_system.components)) in components)
        # A consistent state with cobalt as a trace of 7e-12 mol, released.
        runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
        healthy = copy(reactor.initial)
        healthy[cobalt] = 7e-12
        MultiphaseReactors.make_consistent!(healthy, reactor, runtime)
        carried = MultiphaseReactors.carried_amounts(reactor, healthy)
        @test carried[cobalt] ≈ 7e-12 rtol = 1e-6
        @test carried[1:L.nc .!= cobalt_system.solvent] ≈ healthy[1:L.nc][1:L.nc .!= cobalt_system.solvent] rtol = 1e-6
        # A state that is consistent is left as it is, bit for bit.
        state = copy(healthy)
        @test !MultiphaseReactors.restore_species!(state, reactor, runtime, components)
        @test state == healthy
        # The species of cobalt, by their stoichiometry.
        aqueous = reactor.equations.solutes
        holds = [j for (j, a) in enumerate(aqueous) if reactor.equations.stoichiometry[a, cobalt] != 0]
        @test length(holds) >= 2
        # Within a factor of two of the total, the solver brings the species back itself.
        state[L.solutes[holds]] .+= log(1.5)
        moved = copy(state)
        @test !MultiphaseReactors.restore_species!(state, reactor, runtime, components)
        @test state == moved
        # Lost: the molalities underflow to zero.
        for shift in (-14_000.0, -5.0, 3.0)
            state = copy(healthy)
            state[L.solutes[holds]] .+= shift
            @test MultiphaseReactors.restore_species!(state, reactor, runtime, components)
            @test state[L.solutes] ≈ healthy[L.solutes] atol = 1e-6
            @test state[1:L.differential] == healthy[1:L.differential]
            @test MultiphaseReactors.algebraic_residual(state, reactor, runtime) < 1e-8
        end
        # A frozen component holds its species at their last values: it is not checked.
        runtime.frozen[cobalt] = true
        MultiphaseReactors.update_mask!(runtime, reactor)
        state = copy(healthy)
        state[L.solutes[holds]] .-= 14_000.0
        lost = copy(state)
        @test !MultiphaseReactors.restore_species!(state, reactor, runtime, components)
        @test state == lost

        # A repair modifies the state outside the solver: the callback applied after
        # every step counts it and tells the solver, and the count comes with the result.
        runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
        tolerances = MultiphaseReactors.absolute_tolerances(reactor, 1e-10)
        callbacks, _ = MultiphaseReactors.build_callbacks(MultiphaseReactors.Simulator(reactor, runtime), 1e-8,
            100 .* tolerances[1:L.nc], tolerances[1:L.nc], 100 .* tolerances[L.solid_amount])
        after_step = first(callbacks.discrete_callbacks).affect!
        stub = DatedStub(0.0, copy(healthy), true)
        after_step(stub)
        @test runtime.repairs == 0 && !stub.modified && stub.u == healthy
        for count in 1:2
            stub.u[L.solutes[holds]] .-= 14_000.0
            after_step(stub)
            @test runtime.repairs == count && stub.modified
            @test stub.u[L.solutes] ≈ healthy[L.solutes] atol = 1e-6
        end
        after_step(stub)
        @test runtime.repairs == 2 && !stub.modified
        # None in a simulation of this reactor, as in every test of the suite but this one.
        simulation = simulate(reactor, (0.0, 1440.0))
        @test simulation.repairs == 0
        @test !occursin("repairs", sprint(show, simulation))
        repaired = MultiphaseReactors.Simulation(simulation.model, simulation.solution, simulation.events,
            simulation.element_error, simulation.charge_error, simulation.ionic_strength,
            simulation.time_outside_domain, 3)
        @test occursin("3 repairs of the species of a trace", sprint(show, repaired))
        @test MultiphaseReactors.Simulation(simulation.model, simulation.solution, simulation.events,
            0.0, 0.0, 0.0, 0.0).repairs == 0
    end

    @testset "high ionic strength with a sodium sulfate background" begin
        # Total iron from 8 to about 18 g/L, ionic strength from 1.4 to 1.6 mol/kg: beyond
        # the domain of the B-dot model, a numerical test only.
        ferric, ferrous = index("Fe+3"), index("Fe+2")
        initial = solution(Dict("FeSO4" => 0.020, "Fe2(SO4)3" => 0.0616, "K2SO4" => 0.002,
                "Na2SO4" => 0.6); target = 2.0)
        solids = [pyrite(1.0), mineral_solid(system, "Jarosite(K)")]
        nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
        reactor = ReactorModel(system, model, initial; solids, reactions = [
            dissolution(system, solids, "Pyrite", ElectrochemicalRate(5e-6, ferric, ferrous; order = 0.57)),
            aqueous_reaction(system, "oxidation", Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0,
                    "H2O" => 0.5), MassActionRate(1e-2, [ferrous => 1.0]); open = true),
            precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
        ])
        duration = 14 * 1440.0
        # The activity model is used beyond its limit during the whole simulation: a
        # warning says so, with the duration concerned.
        @test max_ionic_strength(model) == 1.0
        simulation = @test_logs (:warn, r"above the limit of the activity model \(1.0 mol/kg\), during 20200.0 time units out of 20200.0") simulate(reactor, (0.0, duration))
        final = aqueous_state(simulation, duration)
        @test ionic_strength(initial) > 1.3
        @test ionic_strength(final) > 1.5
        @test simulation.ionic_strength ≈ maximum(ionic_strength(aqueous_state(simulation, t; recompute = false))
                                                  for t in simulation.solution.t)
        @test simulation.time_outside_domain ≈ duration
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8
    end

    @testset "consistency is checked by the package" begin
        reactor = ReactorModel(system, model, solution(base))
        u = copy(reactor.initial)
        u[reactor.layout.solutes] .+= 0.3                    # inconsistent algebraic unknowns
        state = make_consistent!(u, reactor)
        @test u ≈ reactor.initial rtol = 1e-9
        @test state.residual < 1e-10
        # Outside its domain the water activity is not finite instead of throwing. The
        # ODE solver probes such states: the right-hand side then returns a large finite
        # number in place of what is not finite, so that the error estimate is finite and
        # the step is rejected. No such value reaches the saved states.
        @test isnan(MultiphaseReactors.ln_water_activity([60.0]))
        @test isfinite(MultiphaseReactors.ln_water_activity([1.0, 2.0]))
        wild = copy(reactor.initial)
        wild[reactor.layout.solutes] .= 10.0                  # molalities of 22000 mol/kg
        runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
        derivative = reactor_rhs!(similar(wild), wild, MultiphaseReactors.Simulator(reactor, runtime), 0.0)
        @test all(isfinite, derivative)
        @test maximum(abs, derivative) >= MultiphaseReactors.REJECTED_VALUE
        # Logarithms beyond the bound are clamped, the others are left as they are.
        @test MultiphaseReactors.bounded_logarithms([1.0, 50.0, -400.0]) == [1.0, 30.0, -400.0]
        inside = [1.0, -3.0]
        @test MultiphaseReactors.bounded_logarithms(inside) === inside
        @test MultiphaseReactors.start_ramp(0.0, 10.0)[[1, end]] ≈ [1e-13, 1e-4]
        @test_throws ErrorException make_consistent!(copy(wild), reactor; tolerance = 0.0)
        # An impossible tolerance turns into an error, not a warning.
        @test_throws ErrorException make_consistent!(u, reactor; tolerance = 0.0)
        @test_throws ArgumentError simulate(reactor, (0.0, 1.0); solver = :euler)
        @test occursin("unknowns", sprint(show, reactor))
    end

    # The events are given to the solver in callbacks whose type does not depend on the
    # model (`build_callbacks`): one vector callback for the events that depend on the state,
    # one discrete callback for the dated events. The four test sets below hold what this
    # grouping changes or must keep.
    acidifying(events; amount = 0.5, k = 2e-5) = begin
        solids = [pyrite(amount)]
        ReactorModel(system, model, solution(base); solids, events, reactions = [dissolution(system, solids,
            "Pyrite", ElectrochemicalRate(k, index("Fe+3"), index("Fe+2"); order = 0.57))])
    end

    @testset "callbacks of the same type for every model" begin
        # The solver is compiled for the type of its callbacks: two models with different
        # solids, reactions and events must give the same one.
        function callback_type(reactor)
            runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
            simulator = MultiphaseReactors.Simulator(reactor, runtime)
            tolerances = MultiphaseReactors.absolute_tolerances(reactor, 1e-10)
            components = 1:reactor.layout.nc
            callbacks, _ = MultiphaseReactors.build_callbacks(simulator, 1e-8, 100 .* tolerances[components],
                tolerances[components], 100 .* tolerances[reactor.layout.solid_amount])
            return typeof(callbacks)
        end
        acid = formula_components(system, "H2SO4")
        bare = ReactorModel(system, model, solution(base))
        busy = acidifying([Addition(100.0, acid, 0.05), Withdrawal(200.0, 0.1),
            Controller(acid; threshold = 2.0, target = 1.6)])
        @test callback_type(bare) === callback_type(busy)
        @test isconcretetype(callback_type(busy))
    end

    @testset "factorisation of the solver fixed, whatever the number of unknowns" begin
        # Left to the solver packages, the factorisation of the linear systems changes
        # above 256 unknowns to that of a library whose threads wait actively: three
        # simulations of 258 unknowns side by side on four cores then took forty times
        # longer each. Both solvers get the factorisation written in Julia.
        for solver in keys(MultiphaseReactors.SOLVERS)
            @test MultiphaseReactors.SOLVERS[solver]().linsolve isa MultiphaseReactors.GenericLUFactorization
        end
    end

    @testset "state events that cross zero together" begin
        # Two controllers with the same threshold: their conditions cross zero at the same
        # time. Both act then, in the order of their declaration: the first brings the pH
        # to 1.7, the second from there to 1.6.
        acid = formula_components(system, "H2SO4")
        reactor = ReactorModel(system, model, solution(base);
            feeds = [Feed(formula_components(system, "NaOH"), 2e-5)],
            events = [Controller(acid; threshold = 2.0, target = 1.7, name = "first"),
                Controller(acid; threshold = 2.0, target = 1.6, name = "second")])
        simulation = simulate(reactor, (0.0, 6000.0))
        controls = [e for e in simulation.events if e.kind == :control]
        @test length(controls) >= 4 && iseven(length(controls))
        for (first_event, second_event) in Iterators.partition(controls, 2)
            @test (first_event.name, second_event.name) == ("first", "second")
            @test first_event.time == second_event.time
            @test first_event.value > 0 && second_event.value > 0
            @test pH(aqueous_state(simulation, first_event.time - 1e-6)) ≈ 2.0 atol = 1e-3
            @test pH(aqueous_state(simulation, first_event.time + 1e-6)) ≈ 1.6 atol = 1e-3
        end
        @test simulation.element_error < 1e-8
    end

    @testset "crossing in the direction that has no effect" begin
        # A base added at once takes the pH above the threshold of an acid controller,
        # without crossing it in time; the dissolution of pyrite then brings the pH back
        # under the threshold. The controller acts on a rise only: at this fall the step
        # stops at the crossing, nothing is added, and the simulation is that of the same
        # model without the controller.
        acid, soda = formula_components(system, "H2SO4"), formula_components(system, "NaOH")
        addition = Addition(100.0, soda, 0.05; name = "base")
        reactor = acidifying([addition, Controller(acid; threshold = 2.0, target = 1.6)])
        controlled = simulate(reactor, (0.0, 3000.0); reltol = 1e-6)
        free = simulate(acidifying([addition]), (0.0, 3000.0); reltol = 1e-6)
        # Ten times the relative tolerance of the solver: the global error is not bounded by
        # the tolerance of one step.
        tolerance = 1e-5
        same(t) = isapprox(pH(aqueous_state(controlled, t)), pH(aqueous_state(free, t)); atol = tolerance) &&
                  isapprox(solid_amount(controlled, "Pyrite", t), solid_amount(free, "Pyrite", t); rtol = tolerance)
        @test pH(aqueous_state(controlled, 101.0)) > 2.05
        @test pH(aqueous_state(controlled, 3000.0)) < 1.95

        # No event is recorded.
        @test !any(e -> e.kind == :control, controlled.events)
        @test [(e.kind, e.name) for e in controlled.events] == [(e.kind, e.name) for e in free.events]

        # The step stopped at the crossing: a state is saved where the pH is the threshold.
        later = findall(>(100.0), controlled.solution.t)
        values = [pH(AqueousState(reactor, controlled.solution.u[i])) for i in later]
        stop = controlled.solution.t[later[argmin(abs.(values .- 2.0))]]
        @test minimum(abs, values .- 2.0) < 1e-8

        # The state is not modified there. Up to the stop the two runs take the same steps:
        # the state at the stop is that of the run without the controller. Nothing is added
        # (the acid of the controller would take the pH to 1.6 and raise the total sulfate),
        # and the simulation is continuous across the stop.
        @test same(stop)
        before, after = aqueous_state(controlled, stop - 1e-6), aqueous_state(controlled, stop + 1e-6)
        @test pH(after) ≈ pH(before) atol = tolerance
        @test after.totals ≈ before.totals rtol = tolerance
        at_stop = findall(==(stop), controlled.solution.t)
        @test all(i -> controlled.solution.u[i] == controlled.solution.u[first(at_stop)], at_stop)

        # After the stop the steps of the two runs differ, and so can their number: the
        # results agree to the tolerance of the solver, not to the last digit.
        @test all(same, (300.0, 1000.0, 3000.0))
        @test controlled.element_error < 1e-8
    end

    @testset "dated events at the same time" begin
        # An addition and a withdrawal at the same time are applied together, in the order
        # of their declaration: the state is saved once before them and once after.
        acid = formula_components(system, "H2SO4")
        reactor = acidifying([Addition(500.0, acid, 0.05; name = "acid"), Withdrawal(500.0, 0.1; name = "sample")];
            k = 1.5e-6)
        simulation = simulate(reactor, (0.0, 1000.0))
        @test [(e.kind, e.name, e.time) for e in simulation.events if e.kind in (:addition, :withdrawal)] ==
              [(:addition, "acid", 500.0), (:withdrawal, "sample", 500.0)]
        # The end of the step, the state before the events, the state after them: three
        # points fixed by the date of the events, whatever steps the solver takes.
        at_event = findall(==(500.0), simulation.solution.t)
        @test length(at_event) == 3
        @test simulation.solution.u[at_event[1]] == simulation.solution.u[at_event[2]]
        before, after = aqueous_state(simulation, 500.0 - 1e-6), aqueous_state(simulation, 500.0 + 1e-6)
        @test pH(after) < pH(before) - 0.1
        @test after.water_mass ≈ 0.9 * before.water_mass rtol = 1e-3
        @test simulation.element_error < 1e-8
    end

    @testset "dated effects of one instant: the state is declared modified" begin
        # One callback of the solver applies all the dated events of an instant, and the
        # solver is told once whether the state was modified. The declaration of one effect
        # must not be undone by the next: two effects at one instant, the first modifies
        # the state and says so, the second says that it modified nothing.
        stub = DatedStub(0.0, [1.0], false)
        events = [MultiphaseReactors.DatedEvent(t -> true,
                integrator -> (integrator.u[1] += 1.0; MultiphaseReactors.mark_modified!(integrator, true); true)),
            MultiphaseReactors.DatedEvent(t -> true,
                integrator -> (MultiphaseReactors.mark_modified!(integrator, false); false))]
        MultiphaseReactors.DatedEffects(events)(stub)
        @test stub.u == [2.0]
        @test stub.modified

        # In a model: a dose of acid at the date at which a feed starts, while a component
        # is frozen and stays so (sodium, absent until a dose of soda brings it later).
        # The dose modifies the state; the event that releases the frozen components at
        # the start of a feed, applied after it, releases nothing.
        sodium_free = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02)
        acid, soda = formula_components(system, "H2SO4"), formula_components(system, "NaOH")
        water = zeros(length(system.components))
        water[system.solvent] = 1.0
        reactor = ReactorModel(system, model, solution(sodium_free); feeds = [Feed(water, [200.0], [1e-3])],
            events = [Addition(200.0, acid, 0.05; name = "acid"), Addition(800.0, soda, 0.01; name = "soda")])
        sodium = findfirst(==("Na+"), species_names(system.components))
        proton = findfirst(==("H+"), species_names(system.components))
        @test reactor.initially_frozen[sodium]
        runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
        runtime.frozen .= reactor.initially_frozen
        MultiphaseReactors.update_mask!(runtime, reactor)
        simulator = MultiphaseReactors.Simulator(reactor, runtime)
        tolerances = MultiphaseReactors.absolute_tolerances(reactor, 1e-10)
        components = 1:reactor.layout.nc
        callbacks, stops = MultiphaseReactors.build_callbacks(simulator, 1e-8, 100 .* tolerances[components],
            tolerances[components] ./ 1000, 100 .* tolerances[reactor.layout.solid_amount]; span = (0.0, 1000.0))
        @test stops == [200.0, 800.0]
        state = copy(reactor.initial)
        MultiphaseReactors.make_consistent!(state, reactor, runtime)
        stub = DatedStub(200.0, state, false)
        dated = last(callbacks.discrete_callbacks)
        @test dated.condition(stub.u, stub.t, stub)
        dated.affect!(stub)
        @test stub.u[proton] ≈ reactor.initial[proton] + 0.05 * acid[proton]
        @test runtime.frozen[sodium]
        @test stub.modified

        # The same model simulated: the result is that of the model without the frozen
        # component (no dose of soda), up to the date of that dose.
        with_frozen = simulate(reactor, (0.0, 700.0); reltol = 1e-8)
        reference = simulate(ReactorModel(system, model, solution(sodium_free); feeds = [Feed(water, [200.0], [1e-3])],
                events = [Addition(200.0, acid, 0.05; name = "acid")]), (0.0, 700.0); reltol = 1e-8)
        for t in (200.0 + 1e-6, 300.0, 700.0)
            @test pH(aqueous_state(with_frozen, t)) ≈ pH(aqueous_state(reference, t)) atol = 1e-6
            @test aqueous_state(with_frozen, t).water_mass ≈ aqueous_state(reference, t).water_mass rtol = 1e-7
        end
        @test with_frozen.element_error < 1e-8
    end

    @testset "saved times as a vector or as a range" begin
        # The options are converted before the solver: a range, a vector of integers or
        # of reals give the same result, and none compiles the solver again. The tolerance
        # is a power of two, the same number as a 32-bit and as a 64-bit real: a tolerance
        # that the conversion changed, were it in its last digit, would change the steps.
        reactor = acidifying(ReactorEvent[]; k = 1.5e-6)
        reltol = 2.0^-20
        reference = simulate(reactor, (0.0, 1000.0); saveat = collect(0.0:250.0:1000.0), reltol)
        # The saved times are those asked for (no event in this case): fixed by the call.
        @test reference.solution.t == [0.0, 250.0, 500.0, 750.0, 1000.0]
        for saveat in (0.0:250.0:1000.0, 0:250:1000, [0, 250, 500, 750, 1000])
            simulation = simulate(reactor, (0.0, 1000.0); saveat, reltol = Float32(reltol), maxiters = Int32(1_000_000))
            @test simulation.solution.t == reference.solution.t
            @test simulation.solution.u == reference.solution.u
        end
    end

    @testset "a simulation does not depend on what ran before" begin
        # Nothing is shared between two simulations: the same model gives the same result,
        # bit for bit, whatever was simulated before in the session. The case is a sensitive
        # one: two identical solids dissolved at a constant rate are exhausted within a few
        # rounding errors of each other, and the date of their exhaustion moves by 4e-7 in
        # relative when a last digit changes somewhere (another optimisation level of the
        # compiler, another kernel of the linear algebra library). The comparison is a
        # strict equality because the runs compared are the same computation, which takes
        # the same steps; from one environment to another the last digits can differ.
        rate_value, amount = 2e-9, 0.0005
        twins() = begin
            solids = [formula_solid(system, name, "FeS2"; amount, molar_volume = 23.94e-6, surface = MonoSize(10e-6))
                      for name in ("Pyrite A", "Pyrite B")]
            ReactorModel(system, model, solution(base); solids,
                reactions = [dissolution(system, solids, solid.name, ConstantRate(rate_value)) for solid in solids])
        end
        span = (0.0, 1.5 * 10e-6 / 2 / (23.94e-6 * rate_value))
        record(simulation) = (simulation.solution.t, simulation.solution.u,
            [(e.kind, e.name, e.time) for e in simulation.events])
        reactor = twins()
        reference = record(simulate(reactor, span))
        @test sort!([name for (kind, name, _) in reference[3] if kind == :exhaustion]) == ["Pyrite A", "Pyrite B"]

        # Other models in between: dated events, a controller, other options, and the model
        # of the case itself with another tolerance.
        acid, soda = formula_components(system, "H2SO4"), formula_components(system, "NaOH")
        simulate(acidifying([Addition(100.0, soda, 0.05), Controller(acid; threshold = 2.0, target = 1.6)]), (0.0, 3000.0))
        simulate(acidifying([Addition(500.0, acid, 0.05), Withdrawal(500.0, 0.1)]; k = 1.5e-6), (0.0, 1000.0);
            saveat = 0.0:250.0:1000.0, reltol = 1e-4)
        simulate(reactor, (0.0, span[2] / 3); reltol = 1e-4)

        @test record(simulate(reactor, span)) == reference          # the same object
        @test record(simulate(twins(), span)) == reference          # the model built again
    end
end
