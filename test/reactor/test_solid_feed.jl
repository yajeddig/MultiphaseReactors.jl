# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Solids brought by a feed or by a dose. Times are in minutes in these tests: the unit of
# the rate constants.

@testset verbose = true "Solid feeds" begin
    T = 315.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"];
        minerals = ["Jarosite(K)"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    names = species_names(aqueous_species(system))
    index(name) = findfirst(==(name), names)
    base = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02, "Na2SO4" => 0.01)
    initial = speciate(SpeciationProblem(system, model,
        solution_recipe(system; recipe = base, pH = 1.8, adjust_with = "H2SO4"); temperature = T))
    # A pulp whose solution is that of the reactor: per kg of water.
    liquor = initial.totals ./ initial.water_mass
    nothing_dissolved = zeros(length(system.components))

    # Spheres of pyrite dissolved at a constant rate per unit of surface: a particle is
    # consumed in `lifetime`, whatever the solution.
    diameter, molar_volume, lifetime = 10e-6, 23.94e-6, 1000.0
    rate_value = diameter / 2 / (molar_volume * lifetime)
    pyrite(; amount = 0.0, reference = amount) = formula_solid(system, "Pyrite", "FeS2";
        amount, molar_volume, surface = MonoSize(diameter), reference)
    reactions(solids) = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))]

    # Reactor fed with a pulp at the residence time τ and withdrawn at the same rate, up to
    # `stop` (never, by default). `load` is the pyrite per kg of water of the pulp.
    function fed_reactor(τ, load; amount = 0.0, stop = Inf)
        solids = [pyrite(; amount, reference = load * initial.water_mass)]
        flow = initial.water_mass / τ
        times, flows, rates = isfinite(stop) ? ([-Inf, stop], [flow, 0.0], [1 / τ, 0.0]) : ([-Inf], [flow], [1 / τ])
        return ReactorModel(system, model, initial; solids, reactions = reactions(solids),
            feeds = [Feed(liquor, times, flows; solids = feed_solids(solids, ["Pyrite" => load]))],
            outflow = Outflow(times, rates))
    end

    # The same reactor reduced to its two equations, integrated by the classical
    # Runge-Kutta method: N the intact amount (number of particles), n the amount left.
    #     dN/dt = F - N / τ        dn/dt = F - 3 N^(1/3) n^(2/3) / lifetime - n / τ
    function reduced(τ, F, t; steps = 20_000)
        f(y) = [F - y[1] / τ, F - 3 * cbrt(max(y[1], 0.0)) * cbrt(max(y[2], 0.0))^2 / lifetime - y[2] / τ]
        y, h = [0.0, 0.0], t / steps
        for _ in 1:steps
            k1 = f(y)
            k2 = f(y .+ h / 2 .* k1)
            k3 = f(y .+ h / 2 .* k2)
            k4 = f(y .+ h .* k3)
            y = y .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        end
        return y
    end

    # Fraction left at steady state when all the particles have the size of their mean
    # volume: the root of 3 a v^(2/3) + v = 1, with a = τ / lifetime.
    function mean_size_fraction(a)
        low, high = 0.0, 1.0
        for _ in 1:200
            middle = (low + high) / 2
            3a * cbrt(middle)^2 + middle > 1 ? (high = middle) : (low = middle)
        end
        return (low + high) / 2
    end

    # Fraction left at steady state when each particle has its own age, the ages being
    # those of a stirred reactor: the mean of (1 - t / lifetime)^3 over exp(-t / τ) / τ,
    # by Simpson's rule.
    function aged_fraction(a; intervals = 20_000)
        g(x) = (1 - x)^3 * exp(-x / a) / a
        h = 1 / intervals
        return h / 3 * (g(0.0) + g(1.0) + 4 * sum(g((2i - 1) * h) for i in 1:intervals÷2) +
                        2 * sum(g(2i * h) for i in 1:intervals÷2-1))
    end

    @testset "pulp fed to a reactor without solid" begin
        τ, load = 500.0, 2e-5
        reactor = fed_reactor(τ, load)
        @test reactor.initial[reactor.layout.solid_count[1]] == 0.0
        simulation = simulate(reactor, (0.0, 10τ); reltol = 1e-9, abstol = 1e-12)
        F = load * initial.water_mass / τ
        for t in (0.02τ, 0.5τ, 2τ, 10τ)
            intact, left = reduced(τ, F, t)
            @test unreacted_amount(simulation, "Pyrite", t) ≈ intact rtol = 1e-6
            @test unreacted_amount(simulation, "Pyrite", t) ≈ F * τ * (1 - exp(-t / τ)) rtol = 1e-7
            @test solid_amount(simulation, "Pyrite", t) ≈ left rtol = 1e-5
            @test mineral_amount(simulation, "Pyrite", t) == solid_amount(simulation, "Pyrite", t)
        end
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8
        @test !any(e -> e.kind == :exhaustion, simulation.events)
    end

    @testset "steady state: particles at the size of their mean volume" begin
        # At steady state the fraction left is the root of 3 a v^(2/3) + v = 1. It is not
        # the fraction left of particles that each have their own age: the surface of the
        # mean volume is above the mean surface, and the conversion is overestimated. The
        # bias, computed here by quadrature, is the price of one population per solid: 0.40,
        # 1.95 and 5.66 points for conversions of 30, 50 and 79 %.
        for (a, bias) in ((0.13, 0.40), (0.28, 1.95), (1.0, 5.66))
            τ, load = a * lifetime, 2e-5
            simulation = simulate(fed_reactor(τ, load), (0.0, 40τ); reltol = 1e-9, abstol = 1e-12)
            left = solid_amount(simulation, "Pyrite", 40τ) / unreacted_amount(simulation, "Pyrite", 40τ)
            @test left ≈ mean_size_fraction(a) rtol = 1e-6
            yield = observe(ResidueYield(system, "S"; scale = 100), simulation, 40τ)
            @test yield ≈ 100 * (1 - left) rtol = 1e-12
            @test yield - 100 * (1 - aged_fraction(a)) ≈ bias atol = 0.01
            @test simulation.element_error < 1e-8
        end
    end

    @testset "continuous, then batch" begin
        # The feed and the withdrawal stop together: from then on the reactor is closed,
        # and the particles, all of the mean size, shrink at the constant rate.
        τ, load, stop = 300.0, 2e-5, 1500.0
        simulation = simulate(fed_reactor(τ, load; stop), (0.0, stop + lifetime); reltol = 1e-9, abstol = 1e-12)
        intact, left = unreacted_amount(simulation, "Pyrite", stop), solid_amount(simulation, "Pyrite", stop)
        @test intact ≈ load * initial.water_mass * (1 - exp(-stop / τ)) rtol = 1e-7
        size = cbrt(left / intact)
        for t in (100.0, 0.5 * size * lifetime, 0.9 * size * lifetime)
            @test unreacted_amount(simulation, "Pyrite", stop + t) ≈ intact rtol = 1e-9
            @test solid_amount(simulation, "Pyrite", stop + t) ≈ intact * (size - t / lifetime)^3 rtol = 1e-5
        end
        exhaustion = only(e for e in simulation.events if e.kind == :exhaustion)
        @test exhaustion.name == "Pyrite"
        @test exhaustion.time ≈ stop + size * lifetime rtol = 2e-3
        @test solid_amount(simulation, "Pyrite", stop + lifetime) == 0.0
        @test observe(ResidueYield(system, "S"), simulation, stop + lifetime) == 1.0
        @test simulation.element_error < 1e-8
        # The reactor is closed after the stop: nothing comes in or goes out any more.
        inputs = simulation.model.layout.inputs
        @test simulation.solution(stop + lifetime)[inputs] ≈ simulation.solution(stop + 1.0)[inputs] rtol = 1e-12
    end

    @testset "change of rate: the step that ends at the date keeps the rates of its period" begin
        # A pulp fed from a date to a reactor without solid, withdrawn from the same date.
        # The right-hand side reads the rates in force from the state of the simulation,
        # and an event changes them at the date. Read from the time, the evaluations made
        # at the end of the step that reaches the date would see the pulp already: the
        # solver then shortens its steps before the date, and the solid holds a trace
        # there.
        τ, load, start = 500.0, 2e-5, 300.0
        solids = [pyrite(; reference = load * initial.water_mass)]
        flow = initial.water_mass / τ
        reactor = ReactorModel(system, model, initial; solids, reactions = reactions(solids),
            feeds = [Feed(liquor, [start], [flow]; solids = feed_solids(solids, ["Pyrite" => load]))],
            outflow = Outflow([start], [1 / τ]))
        amount, count = reactor.layout.solid_amount[1], reactor.layout.solid_count[1]

        # The rates of a runtime are those of the period that holds its time.
        runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
        @test runtime.feed_rates == [0.0] && runtime.outflow_rate == 0.0
        simulator = MultiphaseReactors.Simulator(reactor, runtime)
        state = copy(reactor.initial)
        make_consistent!(state, reactor, runtime)
        closed = reactor_rhs!(similar(state), state, simulator, start)
        @test closed == reactor_rhs!(similar(state), state, simulator, 0.0)
        @test closed[amount] == 0.0 && closed[count] == 0.0
        MultiphaseReactors.set_rates!(runtime, reactor, start)
        @test runtime.feed_rates == [flow] && runtime.outflow_rate == 1 / τ
        fed = reactor_rhs!(similar(state), state, simulator, start)
        @test fed[amount] ≈ flow * load rtol = 1e-14
        @test fed[count] ≈ 1 / τ rtol = 1e-14
        @test MultiphaseReactors.set_rates!(runtime, reactor, prevfloat(start)).feed_rates == [0.0]
        @test MultiphaseReactors.idle_runtime(reactor, start).feed_rates == [flow]

        simulation = simulate(reactor, (0.0, start + 10τ); reltol = 1e-9, abstol = 1e-12)
        # Until the date nothing is brought: the solid holds nothing at the date itself,
        # in the state saved at the end of the step and in the one saved before the event.
        at_start = findall(==(start), simulation.solution.t)
        @test length(at_start) == 3
        @test all(u -> u[amount] == 0.0 && u[count] == 0.0, simulation.solution.u[1:at_start[2]])
        @test simulation.solution.u[at_start[1]] == simulation.solution.u[at_start[3]]
        # After it, the reactor of the test above, started at the date.
        F = load * initial.water_mass / τ
        for t in (0.02τ, 0.5τ, 2τ, 10τ)
            intact, left = reduced(τ, F, t)
            @test unreacted_amount(simulation, "Pyrite", start + t) ≈ F * τ * (1 - exp(-t / τ)) rtol = 1e-7
            @test solid_amount(simulation, "Pyrite", start + t) ≈ left rtol = 1e-5
        end
        @test simulation.element_error < 1e-8

        # A feed whose rate does not change at a date of the withdrawal: the event of that
        # date changes the rate of the withdrawal alone.
        reactor = ReactorModel(system, model, initial; solids, reactions = reactions(solids),
            feeds = [Feed(liquor, flow; solids = feed_solids(solids, ["Pyrite" => load]))],
            outflow = Outflow([-Inf, start], [1 / τ, 2 / τ]))
        runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
        @test runtime.feed_rates == [flow] && runtime.outflow_rate == 1 / τ
        @test MultiphaseReactors.set_rates!(runtime, reactor, start).outflow_rate == 2 / τ
        @test runtime.feed_rates == [flow]
    end

    @testset "reactor charged, then fed" begin
        # A charge of the pulp density of the feed: the intact amount stays that of the
        # charge, and the solid goes from the state of a batch to the steady state.
        τ, load = 300.0, 2e-5
        charge = load * initial.water_mass
        reactor = fed_reactor(τ, load; amount = charge)
        @test reactor.initial[reactor.layout.solid_count[1]] == 1.0
        simulation = simulate(reactor, (0.0, 40τ); reltol = 1e-9, abstol = 1e-12)
        for t in (0.5τ, 3τ, 40τ)
            @test unreacted_amount(simulation, "Pyrite", t) ≈ charge rtol = 1e-7
        end
        @test solid_amount(simulation, "Pyrite", 40τ) / charge ≈ mean_size_fraction(τ / lifetime) rtol = 1e-6
        @test simulation.element_error < 1e-8
    end

    @testset "doses of solid" begin
        # A dose in a reactor without solid behaves as a charge from its date on. A second
        # dose after the exhaustion of the first one reacts again.
        dose, first_date = 2e-5, 200.0
        second_date = first_date + 1.5 * lifetime
        solids = [pyrite(; reference = dose)]
        brought = feed_solids(solids, ["Pyrite" => 1.0])
        @test brought == [1 => 1.0]
        events = [Addition(date, nothing_dissolved, dose; name = "dose", solids = brought) for date in (first_date, second_date)]
        @test events[1].solids == [1 => dose]
        reactor = ReactorModel(system, model, initial; solids, reactions = reactions(solids), events)
        simulation = simulate(reactor, (0.0, second_date + 0.6 * lifetime); reltol = 1e-8)
        @test solid_amount(simulation, "Pyrite", first_date - 1.0) == 0.0
        for date in (first_date, second_date), fraction in (0.1, 0.3, 0.6)
            @test solid_amount(simulation, "Pyrite", date + fraction * lifetime) ≈ dose * (1 - fraction)^3 rtol = 1e-5
        end
        @test [(e.kind, e.name) for e in simulation.events] ==
              [(:addition, "dose"), (:exhaustion, "Pyrite"), (:renewal, "Pyrite"), (:addition, "dose")]
        @test simulation.events[2].time ≈ first_date + lifetime rtol = 5e-3
        @test solid_amount(simulation, "Pyrite", second_date - 1.0) == 0.0
        @test simulation.element_error < 1e-8
        # The particles of the first dose, consumed, stay counted in what the solid would
        # hold had it not reacted: the yield is that of the two doses.
        @test simulation.events[3].value ≈ dose rtol = 1e-12
        @test unreacted_amount(simulation, "Pyrite", first_date + 1.0) ≈ dose rtol = 1e-12
        @test unreacted_amount(simulation, "Pyrite", second_date - 1.0) ≈ dose rtol = 1e-12
        @test unreacted_amount(simulation, "Pyrite", second_date + 0.3 * lifetime) ≈ 2 * dose rtol = 1e-12
        @test observe(ResidueYield(system, "S"), simulation, second_date + 0.3 * lifetime) ≈ 1 - 0.7^3 / 2 rtol = 1e-5

        # The same dose as a charge: the same amounts, the date apart.
        charged = [pyrite(; amount = dose)]
        batch = simulate(ReactorModel(system, model, initial; solids = charged, reactions = reactions(charged)),
            (0.0, 0.6 * lifetime); reltol = 1e-8)
        for fraction in (0.1, 0.3, 0.6)
            @test solid_amount(simulation, "Pyrite", first_date + fraction * lifetime) ≈
                  solid_amount(batch, "Pyrite", fraction * lifetime) rtol = 1e-6
        end
    end

    @testset "dose on a solid already leached" begin
        # The particles of the dose join those of the charge: one population, at the size
        # of the mean volume. Just after the dose the amount is the sum, and the surface is
        # that of the sum of the particles at the mean size.
        charge, date = 2e-5, 0.5 * lifetime
        solids = [pyrite(; amount = charge)]
        dose = Addition(date, nothing_dissolved, 1.0; name = "dose", solids = feed_solids(solids, ["Pyrite" => charge]))
        simulation = simulate(ReactorModel(system, model, initial; solids, reactions = reactions(solids), events = [dose]),
            (0.0, date + 0.2 * lifetime); reltol = 1e-9, abstol = 1e-12)
        @test solid_amount(simulation, "Pyrite", date - 1e-6) ≈ charge / 8 rtol = 1e-6
        @test solid_amount(simulation, "Pyrite", date + 1e-6) ≈ charge * (1 + 1 / 8) rtol = 1e-6
        @test unreacted_amount(simulation, "Pyrite", date) ≈ charge rtol = 1e-12
        @test unreacted_amount(simulation, "Pyrite", date + 1e-6) ≈ 2 * charge rtol = 1e-12
        # Two populations would lose 3 (1/4 + 1) charge / lifetime per unit of time; the mean
        # size, 2 (9/16)^(2/3) charge * 3 / lifetime.
        size = cbrt(9 / 16)
        after(t) = 2 * charge * (size - t / lifetime)^3
        @test solid_amount(simulation, "Pyrite", date + 0.2 * lifetime) ≈ after(0.2 * lifetime) rtol = 1e-5
        @test simulation.element_error < 1e-8
    end

    @testset "solid exhausted, then fed again under a withdrawal" begin
        # A charge consumed in a closed reactor, then a pulp with its withdrawal and a
        # sampling: the particles of the charge leave with the suspension, and what the
        # solid would hold had it not reacted is the balance of what came in and went out.
        τ, load, start, sample = 300.0, 2e-5, 1.5 * lifetime, 1.5 * lifetime + 200.0
        charge = load * initial.water_mass
        solids = [pyrite(; amount = charge)]
        flow = initial.water_mass / τ
        reactor = ReactorModel(system, model, initial; solids, reactions = reactions(solids),
            feeds = [Feed(liquor, [start], [flow]; solids = feed_solids(solids, ["Pyrite" => load]))],
            outflow = Outflow([start], [1 / τ]), events = [Withdrawal(sample, 0.25)])
        simulation = simulate(reactor, (0.0, start + 3τ); reltol = 1e-9, abstol = 1e-12)
        @test [(e.kind, e.name) for e in simulation.events] ==
              [(:exhaustion, "Pyrite"), (:renewal, "Pyrite"), (:withdrawal, "withdrawal")]
        @test simulation.events[2].time == start
        # A reactor that holds the charge and is fed at its pulp density: the charge, until
        # the sampling takes a quarter of it.
        @test unreacted_amount(simulation, "Pyrite", start - 1.0) ≈ charge rtol = 1e-12
        @test unreacted_amount(simulation, "Pyrite", sample - 1.0) ≈ charge rtol = 1e-7
        # At the date of the renewal and at that of the sampling, the state is the one
        # before the event: the particles consumed are counted once.
        @test unreacted_amount(simulation, "Pyrite", start) ≈ charge rtol = 1e-12
        @test unreacted_amount(simulation, "Pyrite", sample) ≈ charge rtol = 1e-7
        after(t) = charge * (1 - 0.25 * exp(-(t - sample) / τ))
        for t in (sample + 1.0, start + τ, start + 3τ)
            @test unreacted_amount(simulation, "Pyrite", t) ≈ after(t) rtol = 1e-7
        end
        # The particles in the reactor are those fed since the start of the pulp.
        fed = charge * (1 - exp(-200.0 / τ))
        @test simulation.solution(sample - 1e-6)[reactor.layout.solid_count[1]] ≈ fed / charge rtol = 1e-6
        @test 0 < solid_amount(simulation, "Pyrite", sample - 1e-6) < fed
        @test simulation.element_error < 1e-8
    end

    @testset "inert solid fed, then washed out" begin
        # A solid that takes part in no reaction follows the equation of a tracer.
        τ, stop, load = 400.0, 1200.0, 3e-4
        gangue = [formula_solid(system, "Gangue", "FeS2"; reference = load)]
        flow = initial.water_mass / τ
        reactor = ReactorModel(system, model, initial; solids = gangue, outflow = Outflow(1 / τ),
            feeds = [Feed(liquor, [-Inf, stop], [flow, 0.0]; solids = feed_solids(gangue, ["Gangue" => load])),
                Feed(liquor, [stop], [flow])])
        simulation = simulate(reactor, (0.0, stop + 3τ); reltol = 1e-10, abstol = 1e-12)
        held = load * initial.water_mass
        for t in (0.5τ, 2τ, stop)
            @test solid_amount(simulation, "Gangue", t) ≈ held * (1 - exp(-t / τ)) rtol = 1e-8
        end
        peak = held * (1 - exp(-stop / τ))
        for t in (τ, 3τ)
            @test solid_amount(simulation, "Gangue", stop + t) ≈ peak * exp(-t / τ) rtol = 1e-8
            @test unreacted_amount(simulation, "Gangue", stop + t) ≈ solid_amount(simulation, "Gangue", stop + t) rtol = 1e-9
        end
        @test aqueous_state(simulation, stop + 3τ).water_mass ≈ initial.water_mass rtol = 1e-8
        @test simulation.element_error < 1e-8
    end

    @testset "start far from the origin of times" begin
        # A reactor fed since ever does not know the origin of times: a short run that
        # starts fifty residence times before zero gives the result of the same run
        # started at zero. The stops placed just after the start are then within the
        # resolution of the time, and are left out.
        ramp = MultiphaseReactors.start_ramp
        @test length(ramp(0.0, 14.0)) == 10
        @test ramp(-0.04, 14.0) == [-0.04 + 14.04 * 10.0^k for k in -14:-5]
        for (t0, t1) in ((-5000.0, -4999.0), (5.0, 5.05), (-52.916667, -52.87), (13.99, 14.0), (1.0e6, 1.0e6 + 1))
            stops = ramp(t0, t1)
            @test !isempty(stops) && issorted(stops)
            @test all(stop -> stop - t0 > eps(abs(t0)), stops)
        end
        τ, load = 100.0, 0.5
        reactor = fed_reactor(τ, load)
        runs = [simulate(reactor, (t0, t0 + 1.0); reltol = 1e-9, abstol = 1e-13) for t0 in (0.0, -50τ, 50τ)]
        amounts = [solid_amount(run, "Pyrite", last(run.solution.t)) for run in runs]
        @test amounts[1] > 0
        @test amounts[2] ≈ amounts[1] rtol = 1e-6
        @test amounts[3] ≈ amounts[1] rtol = 1e-6
    end

    @testset "minerals: sum of their solids" begin
        ore = mineral_solid(system, "Jarosite(K)"; amount = 0.004, name = "Ore jarosite")
        formed = mineral_solid(system, "Jarosite(K)"; amount = 0.001)
        @test (ore.mineral, formed.mineral, pyrite(; amount = 1.0).mineral) == ("Jarosite(K)", "Jarosite(K)", "Pyrite")
        @test (ore.reference, ore.initial) == (0.004, 0.004)
        solids = [ore, formed, pyrite(; amount = 2e-5)]
        simulation = simulate(ReactorModel(system, model, initial; solids, reactions = reactions(solids),
                events = [Withdrawal(100.0, 0.2)]), (0.0, 200.0))
        @test mineral_amount(simulation, "Jarosite(K)", 0.0) ≈ 0.005
        @test mineral_amount(simulation, "Jarosite(K)", 200.0) ≈ 0.004
        @test unreacted_amount(simulation, "Jarosite(K)", 200.0) ≈ 0.004
        @test observe(MineralAmount("Jarosite(K)"; scale = 1000, offset = 1), simulation, 200.0) ≈ 5.0
        @test_throws ArgumentError mineral_amount(simulation, "Goethite", 0.0)
        # Potassium is held by the jarosites only, which do not react: nothing has left.
        @test observe(ResidueYield(system, "K"), simulation, 200.0) ≈ 0.0 atol = 1e-12
        # The pyrite alone, corrected for the withdrawal: 1 - (1 - t / lifetime)^3.
        @test observe(ResidueYield(system, "S"; solids = ["Pyrite"]), simulation, 200.0) ≈ 1 - 0.8^3 rtol = 1e-5
        @test_throws ArgumentError ResidueYield(system, "Cu")
        @test_throws ArgumentError observe(ResidueYield(system, "Na"), simulation, 200.0)
    end

    @testset "what a feed of solid refuses" begin
        water = zeros(length(system.components))
        feed(solids, name) = [Feed(water, 1.0; solids = feed_solids(solids, [name => 1e-5]))]
        build(solids, name; kwargs...) = ReactorModel(system, model, initial; solids, feeds = feed(solids, name), kwargs...)
        # A solid absent at the start needs a reference amount.
        @test_throws ArgumentError formula_solid(system, "Pyrite", "FeS2"; molar_volume, surface = MonoSize(diameter))
        absent = [formula_solid(system, "Gangue", "FeS2")]
        @test_throws ArgumentError build(absent, "Gangue")
        @test build([formula_solid(system, "Gangue", "FeS2"; reference = 1.0)], "Gangue") isa ReactorModel
        # A constant surface is that of the solid present at the start.
        constant = [formula_solid(system, "Pyrite", "FeS2"; amount = 1.0, surface = ConstantSurface(10.0))]
        @test_throws ArgumentError build(constant, "Pyrite")
        # A solid that precipitates.
        jarosite = [mineral_solid(system, "Jarosite(K)"; amount = 0.01)]
        nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
        precipitates = [precipitation(system, jarosite, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6))]
        @test_throws ArgumentError build(jarosite, "Jarosite(K)"; reactions = precipitates)
        @test build(jarosite, "Jarosite(K)") isa ReactorModel
        # A feed brings a solid, it does not take it; the solid exists.
        charged = [pyrite(; amount = 1.0)]
        @test_throws ArgumentError ReactorModel(system, model, initial; solids = charged,
            feeds = [Feed(water, 1.0; solids = [1 => -1e-5])])
        @test_throws ArgumentError ReactorModel(system, model, initial; solids = charged,
            events = [Addition(1.0, water, 1.0; solids = [2 => 1e-5])])
        @test_throws ArgumentError feed_solids(charged, ["Galena" => 1.0])
    end

    @testset "callbacks of the same type with solid feeds" begin
        # The solids that a feed brings add conditions and dated events to the two
        # callbacks of a simulation, not callbacks: their type stays that of every model.
        function callback_type(reactor)
            runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
            simulator = MultiphaseReactors.Simulator(reactor, runtime)
            tolerances = MultiphaseReactors.absolute_tolerances(reactor, 1e-10)
            components = 1:reactor.layout.nc
            callbacks, _ = MultiphaseReactors.build_callbacks(simulator, 1e-8, 100 .* tolerances[components],
                tolerances[components], 100 .* tolerances[reactor.layout.solid_amount])
            return typeof(callbacks)
        end
        bare = ReactorModel(system, model, initial)
        solids = [pyrite(; reference = 2e-5)]
        dosed = ReactorModel(system, model, initial; solids, reactions = reactions(solids),
            events = [Addition(10.0, nothing_dissolved, 2e-5; solids = feed_solids(solids, ["Pyrite" => 1.0]))])
        @test callback_type(bare) === callback_type(fed_reactor(500.0, 2e-5; stop = 100.0)) === callback_type(dosed)
    end
end
