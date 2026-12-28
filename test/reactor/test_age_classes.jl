# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Age classes of a solid brought by a feed. Times are in minutes in these tests: the unit
# of the rate constants.

using ForwardDiff

@testset verbose = true "Age classes" begin
    T = 315.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"]; solvent = "H2O")
    model = activity_model(:bdot, DB, system)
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

    # Reactor without solid at the start, fed with a pulp at the residence time τ and
    # withdrawn at the same rate, up to `stop` (never, by default). `load` is the pyrite
    # per kg of water of the pulp; `classes` the age classes of the pyrite (`nothing`: one
    # population).
    function fed_reactor(τ, load; classes = nothing, stop = Inf, events = ReactorEvent[])
        solids = [pyrite(; reference = load * initial.water_mass)]
        cohorts = classes === nothing ? Pair{String,AgeClasses}[] : ["Pyrite" => classes]
        flow = initial.water_mass / τ
        times, flows, rates = isfinite(stop) ? ([-Inf, stop], [flow, 0.0], [1 / τ, 0.0]) : ([-Inf], [flow], [1 / τ])
        return ReactorModel(system, model, initial; solids,
            reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))],
            feeds = [Feed(liquor, times, flows; solids = feed_solids(solids, ["Pyrite" => load]))],
            outflow = Outflow(times, rates), events, cohorts)
    end

    # Amounts and relative numbers of particles of the solids of the pyrite, the solid
    # itself then its classes, at a time: before an event at that date (`:left`) or after.
    function class_state(simulation, t; side = :left)
        reactor = simulation.model
        u = simulation.solution(t; continuity = side)
        members = findall(solid -> solid.mineral == "Pyrite", reactor.solids)
        return u[reactor.layout.solid_amount[members]], u[reactor.layout.solid_count[members]]
    end

    # Conversion of the pyrite, in %.
    conversion(simulation, t) =
        100 * (1 - mineral_amount(simulation, "Pyrite", t) / unreacted_amount(simulation, "Pyrite", t))

    # Fraction left when each particle has its own age, the ages being those of a stirred
    # reactor fed since `x` lifetimes (since ever by default) at a residence time of `a`
    # lifetimes: the mean of (1 - y)^3 over exp(-y / a) / a, up to the age of the oldest
    # particle that is left, by Simpson's rule.
    function aged_fraction(a, x = Inf; intervals = 20_000)
        oldest = min(x, 1.0)
        g(y) = (1 - y)^3 * exp(-y / a) / a
        h = oldest / intervals
        left = h / 3 * (g(0.0) + g(oldest) + 4 * sum(g((2i - 1) * h) for i in 1:intervals÷2) +
                        2 * sum(g(2i * h) for i in 1:intervals÷2-1))
        return left / (1 - exp(-x / a))
    end

    # `K` classes whose ring covers the lifetime of a particle: a class leaves the ring
    # when the youngest of its particles has reached the lifetime.
    ring(K) = AgeClasses(K, lifetime / (K - 1))

    # Largest error, in points of conversion, accepted with eight classes on such a ring.
    #
    # It was written before the first simulation with age classes was run. A class holds
    # particles whose ages differ by one window at most, and is taken at the size of its
    # mean volume: the error is of second order in the ratio of the window to the lifetime.
    # With σ² = (window / lifetime)² / 12 the variance of the relative sizes in a class, the
    # fraction left is underestimated by 3 σ² times the mean of y (1 - y) over the ages,
    # 0.14 for a residence time of 0.28 lifetime and 0.10 for one lifetime: 0.07 and 0.05
    # point with a window of a seventh of the lifetime. The filling of a class adds an
    # error of third order, estimated at a similar size at this window. About 0.1 point is
    # expected, for a bias of 1.95 and 5.66 points with one population; the threshold
    # leaves a margin of a factor of two to three on this estimate.
    threshold = 0.25

    @testset "steady state: each particle at its own age" begin
        for a in (0.28, 1.0)
            τ, load = a * lifetime, 2e-5
            exact = 100 * (1 - aged_fraction(a))
            # One population: the bias is above the threshold, which tells the two models apart.
            single = simulate(fed_reactor(τ, load), (0.0, 14τ); reltol = 1e-9, abstol = 1e-12)
            @test conversion(single, 14τ) - exact > 4 * threshold
            errors = map((2, 4, 8, 16)) do K
                classes = ring(K)
                window = classes.window
                # Twelve residence times at least, and the ring gone round: the state then
                # repeats itself from one window to the next. The error is the largest of
                # those at four dates of a window.
                n = max(ceil(Int, 12τ / window), K + 2)
                simulation = simulate(fed_reactor(τ, load; classes), (0.0, (n + 1) * window);
                    reltol = 1e-9, abstol = 1e-12)
                @test simulation.element_error < 1e-8
                maximum(abs(conversion(simulation, (n + φ) * window) - exact) for φ in (0.05, 0.35, 0.65, 0.95))
            end
            @test errors[3] < threshold
            @test errors[1] > errors[2] > errors[3] > errors[4]
        end
    end

    @testset "a class is emptied at its own threshold" begin
        # Fed without end, a class empties at every window. It is swept when its particles
        # hold 1e-4 of what they held intact: followed down to the threshold of the other
        # solids, each class costs the solver ten steps or more at every window. These
        # sweeps are not recorded.
        τ, load = lifetime, 2e-5
        reactor = fed_reactor(τ, load; classes = ring(4))
        simulation = simulate(reactor, (0.0, 6 * lifetime); reltol = 1e-9, abstol = 1e-12)
        classes, L = only(reactor.rings).classes, reactor.layout
        left = [u[L.solid_amount[c]] / (u[L.solid_count[c]] * reactor.solids[c].reference)
                for u in simulation.solution.u for c in classes if u[L.solid_count[c]] > 0]
        @test MultiphaseReactors.CLASS_EXHAUSTION == 1e-4
        @test minimum(left) ≈ MultiphaseReactors.CLASS_EXHAUSTION rtol = 1e-2
        @test isempty(simulation.events)
        # The class that is the last of its solid to hold particles is followed as any
        # solid, and dates the exhaustion of the solid: see "feed stopped" below.
        stopped = simulate(fed_reactor(τ, load; classes = ring(4), stop = 2 * lifetime), (0.0, 4 * lifetime);
            reltol = 1e-9, abstol = 1e-12)
        left = [u[L.solid_amount[c]] / (u[L.solid_count[c]] * reactor.solids[c].reference)
                for u in stopped.solution.u for c in classes if u[L.solid_count[c]] > 0]
        @test minimum(left) < 1e-2 * MultiphaseReactors.CLASS_EXHAUSTION
        @test only(e.kind for e in stopped.events) == :exhaustion
    end

    @testset "start of the feed: no particle older than the feed" begin
        # A reactor without solid, fed from the start: after `x` lifetimes the particles
        # are aged `x` lifetimes at most. Same threshold, with eight classes.
        for a in (0.28, 1.0)
            τ, load = a * lifetime, 2e-5
            simulation = simulate(fed_reactor(τ, load; classes = ring(8)), (0.0, 3 * lifetime);
                reltol = 1e-9, abstol = 1e-12)
            for x in (0.1, 0.33, 0.75, 1.2, 2.6)
                @test conversion(simulation, x * lifetime) ≈ 100 * (1 - aged_fraction(a, x)) atol = threshold
            end
            @test simulation.element_error < 1e-8
        end
    end

    @testset "classes that leave the ring" begin
        # A ring shorter than the lifetime: the particles leave it before they are
        # consumed, and join those of the solid itself, amount and number.
        τ, load = 0.5 * lifetime, 2e-5
        classes = AgeClasses(3, 0.1 * lifetime)
        reactor = fed_reactor(τ, load; classes)
        @test [solid.name for solid in reactor.solids] ==
              ["Pyrite", "Pyrite, age class 1", "Pyrite, age class 2", "Pyrite, age class 3"]
        @test all(solid -> solid.mineral == "Pyrite" && solid.reference == reactor.solids[1].reference, reactor.solids)
        @test [r.name for r in reactor.reactions] ==
              ["dissolution of Pyrite"; ["dissolution of Pyrite, age class $k" for k in 1:3]]
        # Two unknowns per class, the extent of its reaction, and the particles consumed.
        @test length(reactor.initial) == length(fed_reactor(τ, load).initial) + 3 * 3 + 1
        simulation = simulate(reactor, (0.0, 8τ); reltol = 1e-9, abstol = 1e-12)
        held = load * initial.water_mass
        # The particles are all counted, through the changes of class and once consumed.
        for t in (0.05τ, 0.5τ, 2τ, 8τ)
            @test unreacted_amount(simulation, "Pyrite", t) ≈ held * (1 - exp(-t / τ)) rtol = 1e-7
        end
        # End of the twentieth window: the third class leaves the ring. What it held goes
        # to the solid itself, and nothing else changes.
        date = 20 * classes.window
        (before, counts_before) = class_state(simulation, date)
        (after, counts_after) = class_state(simulation, date; side = :right)
        @test before[4] > 0 && counts_before[4] > 0
        @test (after[4], counts_after[4]) == (0.0, 0.0)
        @test after[1] ≈ before[1] + before[4] rtol = 1e-14
        @test counts_after[1] ≈ counts_before[1] + counts_before[4] rtol = 1e-14
        @test (after[2:3], counts_after[2:3]) == (before[2:3], counts_before[2:3])
        @test unreacted_amount(simulation, "Pyrite", date + 1e-6) ≈ unreacted_amount(simulation, "Pyrite", date) rtol = 1e-8
        @test mineral_amount(simulation, "Pyrite", date + 1e-6) ≈ mineral_amount(simulation, "Pyrite", date) rtol = 1e-7
        # The solid by its name is the whole of its particles; its classes are solids too.
        amounts = solid_amounts(simulation, 8τ)
        @test solid_amount(simulation, "Pyrite", 8τ) == sum(amounts) == mineral_amount(simulation, "Pyrite", 8τ)
        @test solid_amount(simulation, "Pyrite, age class 2", 8τ) == amounts[3]
        @test tail_share(simulation, "Pyrite", 8τ) ≈ amounts[1] / sum(amounts) rtol = 1e-12
        @test 0.05 < tail_share(simulation, "Pyrite", 8τ) < 0.5
        @test observe(ResidueYield(system, "S"; scale = 100, solids = ["Pyrite"]), simulation, 8τ) ≈
              conversion(simulation, 8τ) rtol = 1e-12
        @test observe(SolidAmount("Pyrite"), simulation, 8τ) == sum(amounts)
        # Nothing is recorded for the classes; the balances hold.
        @test isempty(simulation.events)
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        # Between the particles that each have their age and the single population.
        single = simulate(fed_reactor(τ, load), (0.0, 16τ); reltol = 1e-9, abstol = 1e-12)
        aged = simulate(reactor, (0.0, 16τ); reltol = 1e-9, abstol = 1e-12)
        @test 100 * (1 - aged_fraction(0.5)) < conversion(aged, 16τ) < conversion(single, 16τ)
        @test_throws ArgumentError tail_share(single, "Pyrite", 8τ)
    end

    @testset "withdrawal: the same fraction of every class" begin
        τ, load, date = 0.5 * lifetime, 2e-5, 1.53 * lifetime
        reactor = fed_reactor(τ, load; classes = ring(4), events = [Withdrawal(date, 0.25)])
        simulation = simulate(reactor, (0.0, date + τ); reltol = 1e-9, abstol = 1e-12)
        (before, counts_before) = class_state(simulation, date)
        (after, counts_after) = class_state(simulation, date; side = :right)
        @test count(>(0), before) >= 3
        @test after ≈ 0.75 .* before rtol = 1e-14
        @test counts_after ≈ 0.75 .* counts_before rtol = 1e-14
        # Particles were consumed before the date: they are withdrawn in the same share.
        consumed = only(reactor.rings).consumed
        @test simulation.solution(date)[consumed] > 0
        @test simulation.solution(date; continuity = :right)[consumed] ≈ 0.75 * simulation.solution(date)[consumed] rtol = 1e-14
        held = load * initial.water_mass
        @test unreacted_amount(simulation, "Pyrite", date) ≈ held * (1 - exp(-date / τ)) rtol = 1e-7
        for t in (date + 1.0, date + 0.3τ, date + τ)
            left = 0.75 * (1 - exp(-date / τ)) * exp(-(t - date) / τ) + 1 - exp(-(t - date) / τ)
            @test unreacted_amount(simulation, "Pyrite", t) ≈ held * left rtol = 1e-7
        end
        @test [(e.kind, e.name) for e in simulation.events] == [(:withdrawal, "withdrawal")]
        @test simulation.element_error < 1e-8
    end

    @testset "doses: each in the class of its window" begin
        # A charge, then doses: the windows start with the first dose. The second dose
        # comes in the second window, the third at the very end of a window, after
        # everything is consumed. Each lot of particles is then a population of its own,
        # and shrinks as it would alone.
        charge, dose, window = 2e-5, 1e-5, 200.0
        dates = (300.0, 550.0, 1700.0)
        solids = [pyrite(; amount = charge)]
        events = [Addition(date, nothing_dissolved, 1.0; name = "dose", solids = feed_solids(solids, ["Pyrite" => dose]))
                  for date in dates]
        build(cohorts) = ReactorModel(system, model, initial; solids, events, cohorts,
            reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))])
        reactor = build(["Pyrite" => AgeClasses(3, window)])
        @test MultiphaseReactors.rotation_dates(reactor, only(reactor.rings), 0.0, 2000.0) == collect(500.0:200.0:1700.0)
        simulation = simulate(reactor, (0.0, 2000.0); reltol = 1e-9, abstol = 1e-12)
        alone(amount, date, t) = date <= t <= date + lifetime ? amount * (1 - (t - date) / lifetime)^3 : 0.0
        for t in (100.0, 400.0, 520.0, 800.0, 1200.0, 1450.0, 1900.0)
            expected = [alone(charge, 0.0, t), alone(dose, dates[1], t), alone(dose, dates[2], t), alone(dose, dates[3], t)]
            @test solid_amounts(simulation, t) ≈ expected rtol = 1e-5 atol = 1e-12
            @test solid_amount(simulation, "Pyrite", t) ≈ sum(expected) rtol = 1e-5
            @test unreacted_amount(simulation, "Pyrite", t) ≈ charge + dose * count(<(t), dates) rtol = 1e-9
        end
        @test tail_share(simulation, "Pyrite", 400.0) ≈ charge * 0.6^3 / (charge * 0.6^3 + dose * 0.9^3) rtol = 1e-5
        # One population gives another result: the particles then share one size.
        single = simulate(build(Pair{String,AgeClasses}[]), (0.0, 800.0); reltol = 1e-9, abstol = 1e-12)
        @test !isapprox(solid_amount(single, "Pyrite", 800.0), solid_amount(simulation, "Pyrite", 800.0); rtol = 1e-2)
        # The events are those of the solid, not of its classes: exhausted when the last
        # class is, fed again with the third dose.
        @test [(e.kind, e.name) for e in simulation.events] ==
              [(:addition, "dose"), (:addition, "dose"), (:exhaustion, "Pyrite"), (:renewal, "Pyrite"), (:addition, "dose")]
        @test simulation.events[3].time ≈ dates[2] + lifetime rtol = 5e-3
        @test simulation.events[4].value ≈ charge + 2 * dose rtol = 1e-9
        @test mineral_amount(simulation, "Pyrite", 1600.0) == 0.0
        @test observe(ResidueYield(system, "S"), simulation, 1600.0) == 1.0
        @test observe(ResidueYield(system, "S"), simulation, 1900.0) ≈ 1 - dose * 0.8^3 / (charge + 3 * dose) rtol = 1e-5
        @test simulation.element_error < 1e-8
    end

    @testset "dose at the end of a window, to the rounding" begin
        # The third window ends at 50.3 + 3 * 100.1, which is not the number 350.6: the
        # dose given at 350.6 still goes to the class of the window that starts, and the
        # integration stops once.
        charge, dose, window = 2e-5, 1e-5, 100.1
        dates = (50.3, 350.6)
        @test dates[1] + 3 * window != dates[2]
        solids = [pyrite(; amount = charge)]
        events = [Addition(date, nothing_dissolved, 1.0; solids = feed_solids(solids, ["Pyrite" => dose])) for date in dates]
        reactor = ReactorModel(system, model, initial; solids, events, cohorts = ["Pyrite" => AgeClasses(4, window)],
            reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))])
        simulation = simulate(reactor, (0.0, 500.0); reltol = 1e-9, abstol = 1e-12)
        @test all(==(dates[2]), filter(t -> abs(t - dates[2]) < 1e-6, simulation.solution.t))
        alone(amount, date, t) = date <= t <= date + lifetime ? amount * (1 - (t - date) / lifetime)^3 : 0.0
        @test solid_amounts(simulation, 500.0) ≈
              [alone(charge, 0.0, 500.0), alone(dose, dates[1], 500.0), alone(dose, dates[2], 500.0), 0.0, 0.0] rtol = 1e-5
        same(date, known) = MultiphaseReactors.same_date(date, known, 1e-9)
        @test same(350.59999999999997, [50.3, 350.6]) === 350.6
        @test same(350.6000001, [50.3, 350.6]) === 350.6000001
        @test same(10.0, Float64[]) === 10.0
    end

    @testset "feed stopped: every class goes on alone" begin
        τ, load, stop = 0.5 * lifetime, 2e-5, 2.02 * lifetime
        classes = ring(4)
        simulation = simulate(fed_reactor(τ, load; classes, stop), (0.0, stop + 1.5 * lifetime);
            reltol = 1e-9, abstol = 1e-12)
        # The classes turn once more, at the end of the window in which the feed stopped.
        start = 7 * classes.window
        @test stop < start < stop + classes.window
        (amounts, counts) = class_state(simulation, start; side = :right)
        reference = simulation.model.solids[1].reference
        sizes = [counts[i] > 0 ? cbrt(amounts[i] / (counts[i] * reference)) : 0.0 for i in eachindex(amounts)]
        @test count(>(0), sizes) >= 3
        # From then on the reactor is closed: every class shrinks at the constant rate.
        for x in (0.05, 0.2, 0.45)
            (later, later_counts) = class_state(simulation, start + x * lifetime)
            expected = [counts[i] * reference * max(sizes[i] - x, 0.0)^3 for i in eachindex(amounts)]
            @test later ≈ expected rtol = 1e-5 atol = 1e-6 * load
            @test unreacted_amount(simulation, "Pyrite", start + x * lifetime) ≈ unreacted_amount(simulation, "Pyrite", stop + 1.0) rtol = 1e-9
        end
        # One event, when the last class is consumed.
        exhaustion = only(simulation.events)
        @test (exhaustion.kind, exhaustion.name) == (:exhaustion, "Pyrite")
        @test exhaustion.time ≈ start + maximum(sizes) * lifetime rtol = 2e-3
        @test mineral_amount(simulation, "Pyrite", stop + 1.5 * lifetime) == 0.0
        @test observe(ResidueYield(system, "S"), simulation, stop + 1.5 * lifetime) == 1.0
        @test simulation.element_error < 1e-8
    end

    @testset "copies of a reaction: its parameters, one extent" begin
        # Pyrite that leaves part of its sulfur as elemental sulfur, in a closed reactor.
        charge, dose = 2e-5, 1e-5
        solids = [pyrite(; amount = charge), mineral_solid(system, DB.minerals["S(alpha)"])]
        reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value); coproducts = ["S(alpha)" => 0.6])]
        events = [Addition(date, nothing_dissolved, 1.0; solids = feed_solids(solids, ["Pyrite" => dose])) for date in (150.0, 420.0)]
        build(cohorts) = ReactorModel(system, model, initial; solids, reactions, events, cohorts)
        single, aged = build(Pair{String,AgeClasses}[]), build(["Pyrite" => AgeClasses(3, 200.0)])
        @test aged.parameter_names == single.parameter_names == ["dissolution of Pyrite / S(alpha)"]
        @test aged.parameters == [0.6]
        @test [solid.name for solid in aged.solids][1:2] == ["Pyrite", "S(alpha)"]
        sulfur = aged.layout.solid_amount[2]
        for value in (0.6, 0.9)
            simulation = simulate(aged, (0.0, 700.0); parameters = [value], reltol = 1e-9, abstol = 1e-12)
            dissolved = charge + 2 * dose - mineral_amount(simulation, "Pyrite", 700.0)
            @test dissolved > 0.5 * charge
            @test extent(simulation, "dissolution of Pyrite", 700.0) ≈ dissolved rtol = 1e-8
            @test extent(simulation, "dissolution of Pyrite, age class 1", 700.0) ≈
                  dose - solid_amount(simulation, "Pyrite, age class 1", 700.0) rtol = 1e-8
            @test solid_amount(simulation, "S(alpha)", 700.0) ≈ value * dissolved rtol = 1e-8
            @test simulation.element_error < 1e-8
        end
        # The derivative goes through the changes of class.
        final(c) = simulate(aged, (0.0, 700.0); parameters = [c], reltol = 1e-9, abstol = 1e-12).solution.u[end]
        dissolved = charge + 2 * dose - sum(final(0.6)[aged.layout.solid_amount[[1, 3, 4, 5]]])
        @test ForwardDiff.derivative(c -> final(c)[sulfur], 0.6) ≈ dissolved rtol = 1e-7
    end

    @testset "what age classes refuse" begin
        @test_throws ArgumentError AgeClasses(1, 100.0)
        @test_throws ArgumentError AgeClasses(4, 0.0)
        @test_throws ArgumentError AgeClasses(4, Inf)
        solids = [pyrite(; amount = 2e-5), formula_solid(system, "Gangue", "FeS2"; reference = 1e-5)]
        reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))]
        feed(names...) = [Feed(liquor, 1e-3; solids = feed_solids(solids, [name => 1e-5 for name in names]))]
        build(feeds, cohorts; solids = solids) = ReactorModel(system, model, initial; solids, reactions, feeds, cohorts)
        ages = AgeClasses(4, 100.0)
        reactor = build(feed("Pyrite", "Gangue"), ["Pyrite" => ages])
        @test length(reactor.solids) == 6 && only(reactor.rings).classes == [3, 4, 5, 6]
        @test reactor.ring_of == [1, 0, 1, 1, 1, 1]
        # The solids and the reactions given are left as they are.
        @test length(solids) == 2 && length(reactions) == 1
        # A solid that no feed brings; a solid without geometric surface; a solid given
        # twice; a solid that does not exist.
        @test_throws ArgumentError build(feed("Gangue"), ["Pyrite" => ages])
        @test_throws ArgumentError build(feed("Pyrite", "Gangue"), ["Gangue" => ages])
        @test_throws ArgumentError build(feed("Pyrite"), ["Pyrite" => ages, "Pyrite" => ages])
        @test_throws ArgumentError build(feed("Pyrite"), ["Galena" => ages])
        # A solid that has the name of a class.
        @test_throws ArgumentError build(feed("Pyrite"), ["Pyrite" => ages];
            solids = [solids[1], formula_solid(system, "Pyrite, age class 2", "FeS2")])
        # Without age classes the model is the one it was.
        plain_model = build(feed("Pyrite", "Gangue"), Pair{String,AgeClasses}[])
        @test isempty(plain_model.rings) && all(iszero, plain_model.ring_of) && all(isempty, plain_model.copies)
        @test length(plain_model.initial) == length(ReactorModel(system, model, initial; solids, reactions,
            feeds = feed("Pyrite", "Gangue")).initial)
    end

    @testset "start far from the origin of times, callbacks of the same type" begin
        # The windows start with the simulation for a reactor fed since ever: a run that
        # starts fifty residence times before zero gives the result of the same run
        # started at zero.
        τ, load = 100.0, 0.5
        reactor = fed_reactor(τ, load; classes = AgeClasses(3, 0.4))
        runs = [simulate(reactor, (t0, t0 + 1.0); reltol = 1e-9, abstol = 1e-13) for t0 in (0.0, -50τ)]
        states = [class_state(run, last(run.solution.t)) for run in runs]
        @test count(>(0), first(states[1])) == 3
        @test first(states[2]) ≈ first(states[1]) rtol = 1e-6
        @test last(states[2]) ≈ last(states[1]) rtol = 1e-6
        # The classes add conditions and dated events to the callbacks of a simulation,
        # not callbacks: their type stays that of every model.
        function callback_type(reactor)
            runtime = MultiphaseReactors.idle_runtime(reactor, 0.0)
            simulator = MultiphaseReactors.Simulator(reactor, runtime)
            tolerances = MultiphaseReactors.absolute_tolerances(reactor, 1e-10)
            components = 1:reactor.layout.nc
            callbacks, stops = MultiphaseReactors.build_callbacks(simulator, 1e-8, 100 .* tolerances[components],
                tolerances[components], 100 .* tolerances[reactor.layout.solid_amount]; span = (0.0, 1.0))
            return typeof(callbacks), stops
        end
        (bare_type, bare_stops), (aged_type, aged_stops) = callback_type(ReactorModel(system, model, initial)), callback_type(reactor)
        @test bare_type === aged_type
        @test isempty(bare_stops) && aged_stops ≈ [0.4, 0.8]
    end
end
