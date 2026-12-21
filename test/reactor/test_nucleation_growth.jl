# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Precipitation by nucleation and growth on the surface of the crystals, on gypsum. The
# times are in seconds. A large mass of water keeps the supersaturation constant where
# a closed form is wanted.
@testset verbose = true "Nucleation and growth" begin
    T = 298.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Ca+2", "Na+", "Cl-"];
        minerals = ["Gypsum"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    # Equimolar mixture of calcium chloride and sodium sulfate, mol per kg of water.
    mixture(concentration; water = 1.0, temperature = T) = speciate(SpeciationProblem(system, model,
        solution_recipe(system; water_mass = water, totals = Dict("Ca+2" => concentration,
            "SO4-2" => concentration, "Na+" => 2 * concentration, "Cl-" => 2 * concentration)); temperature))
    nu, ln_k = mineral_constants(system, "Gypsum", T)
    volume = mineral_solid(system, "Gypsum").molar_volume            # m3/mol
    gypsum_law(; options...) = NucleationGrowthRate(nu, ln_k; ions = 2, molar_volume = volume, options...)
    function reactor(initial, law; amount = 0.0, options...)
        solids = [mineral_solid(system, "Gypsum"; amount)]
        return ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", law)], options...)
    end
    ln_omega(state) = log(10) * saturation_index(state, "Gypsum")
    # First time at which a function of time that increases reaches a level.
    function crossing(f, level, low, high)
        for _ in 1:200
            middle = (low + high) / 2
            f(middle) < level ? (low = middle) : (high = middle)
        end
        return (low + high) / 2
    end

    @testset "law" begin
        law = gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 1e-6, order = 2,
            nucleation_energy = 40e3, growth_energy = 60e3)
        R = MultiphaseReactors.GAS_CONSTANT
        # Nucleation on the logarithm of the whole saturation ratio; nothing at saturation
        # nor below it.
        @test MultiphaseReactors.nucleation_rate(law, 1.2, T) ≈ 1e9 * exp(-27.0 / 1.2^2)
        @test MultiphaseReactors.nucleation_rate(law, 0.0, T) == 0
        @test MultiphaseReactors.nucleation_rate(law, -0.5, T) == 0
        @test MultiphaseReactors.nucleation_rate(law, 1e-3, T) == 0                # exp(-2.7e7)
        # Temperature: activation energy on the prefactor, barrier in (T_ref / T)^3.
        warm = 313.15
        @test MultiphaseReactors.nucleation_rate(law, 1.2, warm) ≈
              1e9 * exp(-40e3 / R * (1 / warm - 1 / T)) * exp(-27.0 * (T / warm)^3 / 1.2^2)
        # Surface of N spheres of the same size holding n mol.
        amount, count = 2e-3, 5e8
        diameter = cbrt(6 * amount * volume / (π * count))
        @test MultiphaseReactors.crystal_surface(volume, amount, count) ≈ count * π * diameter^2
        @test MultiphaseReactors.crystal_surface(volume, 0.0, count) == 0
        @test MultiphaseReactors.crystal_surface(volume, amount, 0.0) == 0
        @test MultiphaseReactors.crystal_amount(law, diameter) ≈ amount / count
        # Rates in a solution: growth on Ω^(1/2), its own activation energy, and the amount
        # of the nuclei.
        state = mixture(0.05; temperature = warm)
        context = MultiphaseReactors.RateContext(state.ln_activities, state.molalities, state.water_mass,
            warm, 0.0, 0.0)
        formed, births = MultiphaseReactors.crystal_rates(law, context, amount, count)
        # The law holds the constant of the solid (here that of 25 degC).
        saturation = MultiphaseReactors.ln_saturation(nu, ln_k, state.ln_activities)
        @test births ≈ MultiphaseReactors.nucleation_rate(law, saturation, warm)
        growth = 1e-6 * exp(-60e3 / R * (1 / warm - 1 / T)) * (exp(saturation / 2) - 1)^2
        @test formed ≈ growth * MultiphaseReactors.crystal_surface(volume, amount, count) +
                       MultiphaseReactors.crystal_amount(law, 1e-9) * births
        # Below saturation: the crystals shrink, none is formed.
        dilute = mixture(0.005)
        context = MultiphaseReactors.RateContext(dilute.ln_activities, dilute.molalities, dilute.water_mass,
            T, 0.0, 0.0)
        formed, births = MultiphaseReactors.crystal_rates(law, context, amount, count)
        @test formed < 0 && births == 0
        @test first(MultiphaseReactors.crystal_rates(law, context, 0.0, count)) == 0
        # The derivatives are finite at the empty state, where the surface starts as a
        # power 2/3 of the amount.
        state = mixture(0.05)
        context = MultiphaseReactors.RateContext(state.ln_activities, state.molalities, state.water_mass,
            T, 0.0, 0.0)
        jacobian = MultiphaseReactors.ForwardDiff.jacobian(
            x -> collect(MultiphaseReactors.crystal_rates(law, context, x[1], x[2])), [0.0, 0.0])
        @test all(isfinite, jacobian)
        # What the law refuses.
        @test_throws ArgumentError gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 1e-6, order = 0.5)
        @test_throws ArgumentError gypsum_law(nucleation = -1.0, barrier = 27.0, growth = 1e-6)
        @test_throws ArgumentError NucleationGrowthRate(nu, ln_k; ions = 2, molar_volume = NaN,
            nucleation = 1e9, barrier = 27.0, growth = 1e-6)
        @test_throws ArgumentError MultiphaseReactors.rate(law, context)
        # A solid present at the start has crystals, an absent one has none, and the
        # surface is that of the crystals.
        seeded = [mineral_solid(system, "Gypsum"; amount = 1e-3)]
        @test_throws ArgumentError precipitation(system, seeded, "Gypsum", law)
        absent = [mineral_solid(system, "Gypsum")]
        @test_throws ArgumentError precipitation(system, absent, "Gypsum",
            gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 1e-6, crystals = 1e6))
        rough = [mineral_solid(system, "Gypsum"; amount = 1e-3, surface = ConstantSurface(1.0))]
        @test_throws ArgumentError precipitation(system, rough, "Gypsum",
            gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 1e-6, crystals = 1e6))
    end

    @testset "growth alone on seeds, constant supersaturation" begin
        # No nucleation: the number of crystals is constant and their radius grows
        # linearly, r = r0 + V_m K t, so that the cube root of the amount is linear in time.
        water, seeds, size = 1e6, 1e-3, 2e-6
        initial = mixture(0.05; water)
        count = seeds * volume / (π / 6 * size^3)
        law = gypsum_law(nucleation = 0.0, barrier = 27.0, growth = 1e-5, order = 2, crystals = count)
        simulation = simulate(reactor(initial, law; amount = seeds), (0.0, 2000.0))
        K = 1e-5 * (exp(ln_omega(initial) / 2) - 1)^2
        for t in (100.0, 500.0, 2000.0)
            radius = size / 2 + volume * K * t
            @test solid_amount(simulation, "Gypsum", t) ≈ count * 4π / 3 * radius^3 / volume rtol = 1e-5
            @test crystal_count(simulation, "Gypsum", t) ≈ count rtol = 1e-12
        end
        @test solid_amount(simulation, "Gypsum", 2000.0) > 5 * seeds         # the radius has nearly doubled
        # The supersaturation has not moved.
        @test ln_omega(aqueous_state(simulation, 2000.0)) ≈ ln_omega(initial) rtol = 1e-5
        @test simulation.element_error < 1e-12 && simulation.charge_error < 1e-12
    end

    @testset "nucleation alone, constant supersaturation" begin
        # No growth: N = J W t, and the solid is the sum of its nuclei.
        water = 1e3
        initial = mixture(0.05; water)
        law = gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 0.0)
        # Without growth the solid is nothing but nuclei: the warning about their share is expected.
        simulation = @test_logs (:warn, r"is the mass of its nuclei") match_mode = :any simulate(reactor(initial, law), (0.0, 1000.0))
        J = 1e9 * exp(-27.0 / ln_omega(initial)^2)
        for t in (1.0, 100.0, 1000.0)
            @test crystal_count(simulation, "Gypsum", t) ≈ J * water * t rtol = 1e-6
            @test solid_amount(simulation, "Gypsum", t) ≈
                  MultiphaseReactors.crystal_amount(law, 1e-9) * J * water * t rtol = 1e-6
        end
    end

    @testset "nucleation and growth, constant supersaturation" begin
        # Spheres of the same size: n = (9π/16) V_m^2 K^3 J W t^4 once the amount of the
        # nuclei is negligible. Crystals that keep the size of their age would give π/3
        # in place of 9π/16: the closure of the package gives 27/16 as much.
        water = 1.0
        initial = mixture(0.05; water)
        law = gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 1e-6, order = 2)
        simulation = simulate(reactor(initial, law), (0.0, 20000.0))
        J = 1e9 * exp(-27.0 / ln_omega(initial)^2)
        K = 1e-6 * (exp(ln_omega(initial) / 2) - 1)^2
        closure(t) = 9π / 16 * volume^2 * K^3 * J * water * t^4
        exact(t) = π / 3 * volume^2 * K^3 * J * water * t^4
        for (t, accuracy) in ((2000.0, 1e-2), (5000.0, 3e-3), (20000.0, 1e-3))
            @test crystal_count(simulation, "Gypsum", t) ≈ J * water * t rtol = 1e-5
            @test solid_amount(simulation, "Gypsum", t) ≈ closure(t) rtol = accuracy
        end
        @test closure(1.0) / exact(1.0) ≈ 27 / 16
        # At the start the solid is the sum of its nuclei.
        @test solid_amount(simulation, "Gypsum", 0.01) ≈
              MultiphaseReactors.crystal_amount(law, 1e-9) * J * water * 0.01 rtol = 0.05
        @test all(t -> solid_amount(simulation, "Gypsum", t) > 0, 10 .^ range(-3, log10(20000.0), 60))
        @test ln_omega(aqueous_state(simulation, 20000.0)) ≈ ln_omega(initial) rtol = 1e-6
        # Time at which a given amount is reached: it varies as (J K^3)^(-1/4), and
        # decreases when the supersaturation increases.
        level = 1e-12
        times = map((0.05, 0.075, 0.1)) do concentration
            start = mixture(concentration; water)
            run = simulate(reactor(start, law), (0.0, 20000.0))
            rate = 1e9 * exp(-27.0 / ln_omega(start)^2) * (1e-6 * (exp(ln_omega(start) / 2) - 1)^2)^3
            crossing(t -> solid_amount(run, "Gypsum", t), level, 0.0, 20000.0) => rate
        end
        @test first(times[1]) > first(times[2]) > first(times[3])
        @test first(times[1]) / first(times[2]) ≈ (last(times[2]) / last(times[1]))^(1 / 4) rtol = 0.01
        @test first(times[2]) / first(times[3]) ≈ (last(times[3]) / last(times[2]))^(1 / 4) rtol = 0.01
    end

    @testset "closed reactor: induction, equilibrium, balances" begin
        # One kilogram of water: the supersaturation is consumed and the solution ends at
        # equilibrium with the gypsum, as with the law that keeps a solid at equilibrium.
        law = gypsum_law(nucleation = 1e12, barrier = 27.0, growth = 1e-5)
        duration = 2e5
        runs = map((0.05, 0.075, 0.1)) do concentration
            initial = mixture(concentration)
            simulation = simulate(reactor(initial, law), (0.0, duration))
            final = aqueous_state(simulation, duration)
            @test abs(saturation_index(final, "Gypsum")) < 1e-3
            @test simulation.element_error < 1e-12
            @test simulation.charge_error < 1e-12
            @test [(e.kind, e.name, e.time) for e in simulation.events] == [(:appearance, "Gypsum", 0.0)]
            formed = solid_amount(simulation, "Gypsum", duration)
            @test formed ≈ concentration - final.totals[findfirst(==("Ca+2"), species_names(system.components))] rtol = 1e-8
            # Same final state as the relaxation to equilibrium.
            solids = [mineral_solid(system, "Gypsum")]
            relaxed = simulate(ReactorModel(system, model, initial; solids, reactions = [precipitation(system,
                    solids, "Gypsum", fast_equilibrium(nu, ln_k; ions = 2, k = 1e-2))]), (0.0, duration))
            @test formed ≈ solid_amount(relaxed, "Gypsum", duration) rtol = 1e-3
            # Time at which 2 % of the final amount has formed.
            crossing(t -> solid_amount(simulation, "Gypsum", t), 0.02 * formed, 0.0, duration)
        end
        # The size of the nucleus hardly matters while it is small: from 0.3 to 3 nm the
        # time at which 2 % of the solid has formed moves by less than 0.1 %.
        delays = map((0.3e-9, 3e-9)) do size
            sized = gypsum_law(nucleation = 1e12, barrier = 27.0, growth = 1e-5, nucleus_size = size)
            simulation = simulate(reactor(mixture(0.1), sized), (0.0, duration))
            crossing(t -> solid_amount(simulation, "Gypsum", t), 0.02 * solid_amount(simulation, "Gypsum", duration), 0.0, duration)
        end
        @test delays[1] ≈ delays[2] rtol = 1e-3
        @test delays[1] ≈ runs[3] rtol = 1e-3
        # The induction time decreases when the supersaturation increases.
        @test runs[1] > 10 * runs[2] && runs[2] > 2 * runs[3] > 0
        # The amount formed sees the nucleation and the growth through A_n k_g^3 only:
        # eight times more nuclei that grow half as fast give the same amount at every
        # time, with eight times more crystals. Likewise for Ea_n + 3 Ea_g away from the
        # reference temperature.
        times = [1e4, 2e4, 3e4, 6e4, duration]
        amounts(simulation) = [solid_amount(simulation, "Gypsum", t) for t in times]
        reference = simulate(reactor(mixture(0.05), law), (0.0, duration))
        traded = simulate(reactor(mixture(0.05), gypsum_law(nucleation = 8e12, barrier = 27.0, growth = 0.5e-5)), (0.0, duration))
        @test 0.01 < amounts(reference)[2] / amounts(reference)[end] < 0.95
        @test amounts(traded) ≈ amounts(reference) rtol = 1e-4
        @test crystal_count(traded, "Gypsum", duration) ≈ 8 * crystal_count(reference, "Gypsum", duration) rtol = 1e-4
        # The solid is made by the growth of its crystals: the mass of their nuclei is a
        # negligible share of it, and no warning is given.
        @test 0 < nuclei_fraction(reference, "Gypsum", duration) < 1e-9
        @test nuclei_fraction(traded, "Gypsum", duration) ≈ 8 * nuclei_fraction(reference, "Gypsum", duration) rtol = 1e-3
        @test nuclei_fraction(reference, "Gypsum", 0.0) == 0
        @test_logs min_level = Base.CoreLogging.Warn simulate(reactor(mixture(0.05), law), (0.0, duration))
        # A growth so slow that the solid is the mass of its nuclei: the share is not small
        # any more, the invariance is lost, and the simulation says so.
        nuclei = gypsum_law(nucleation = 1e21, barrier = 12.0, growth = 1e-14)
        made = @test_logs (:warn, r"mass of its nuclei") match_mode = :any simulate(reactor(mixture(0.05), nuclei), (0.0, 2e4))
        @test nuclei_fraction(made, "Gypsum", 2e4) > 0.99
        @test solid_amount(made, "Gypsum", 2e4) > 1e-3
        @test_throws ArgumentError nuclei_fraction(made, "Anhydrite", 1.0)
        warm = 313.15
        heated(; options...) = simulate(reactor(mixture(0.05; temperature = warm), gypsum_law(nucleation = 1e12,
                barrier = 27.0, growth = 1e-5; options...)), (0.0, duration))
        @test amounts(heated(nucleation_energy = 9e4, growth_energy = 0.0)) ≈
              amounts(heated(nucleation_energy = 0.0, growth_energy = 3e4)) rtol = 1e-4
        @test !isapprox(amounts(heated(nucleation_energy = 9e4))[1], amounts(heated())[1]; rtol = 0.1)
    end

    @testset "dissolution, exhaustion, new nucleation" begin
        # Seeds in a solution below saturation dissolve entirely: the solid and its
        # crystals disappear. Calcium sulfate added later makes the solution
        # supersaturated: the solid nucleates again, from no crystal.
        initial = mixture(0.005)
        seeds, size = 1e-4, 5e-6
        count = seeds * volume / (π / 6 * size^3)
        law = gypsum_law(nucleation = 1e12, barrier = 27.0, growth = 1e-5, crystals = count)
        salt = formula_components(system, "CaSO4")
        simulation = simulate(reactor(initial, law; amount = seeds,
                events = [Addition(5e4, salt, 0.08; name = "salt")]), (0.0, 3e5))
        kinds = [(e.kind, e.name) for e in simulation.events]
        @test kinds == [(:exhaustion, "Gypsum"), (:addition, "salt"), (:appearance, "Gypsum")]
        exhausted = simulation.events[1].time
        @test 0 < exhausted < 5e4
        @test solid_amount(simulation, "Gypsum", exhausted / 2) < seeds
        @test crystal_count(simulation, "Gypsum", exhausted / 2) ≈ count rtol = 1e-10   # they shrink together
        @test solid_amount(simulation, "Gypsum", 4e4) == 0
        @test crystal_count(simulation, "Gypsum", 4e4) == 0
        @test simulation.events[3].time ≈ 5e4
        @test solid_amount(simulation, "Gypsum", 3e5) > 0.01
        @test 0 < crystal_count(simulation, "Gypsum", 3e5) != count
        @test abs(saturation_index(aqueous_state(simulation, 3e5), "Gypsum")) < 1e-3
        @test simulation.element_error < 1e-12 && simulation.charge_error < 1e-12
    end

    @testset "withdrawal" begin
        # A sample takes the crystals with the solid.
        initial = mixture(0.05; water = 1e3)
        law = gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 0.0)
        simulation = @test_logs (:warn, r"is the mass of its nuclei") match_mode = :any simulate(
            reactor(initial, law; events = [Withdrawal(500.0, 0.25)]), (0.0, 1000.0))
        before, after = crystal_count(simulation, "Gypsum", 500.0 - 1e-6), crystal_count(simulation, "Gypsum", 500.0 + 1e-6)
        @test after ≈ 0.75 * before rtol = 1e-6
        @test solid_amount(simulation, "Gypsum", 500.0 + 1e-6) ≈ 0.75 * solid_amount(simulation, "Gypsum", 500.0 - 1e-6) rtol = 1e-6
    end

    @testset "scale of the equation of the number of crystals" begin
        initial = mixture(0.05)
        law = gypsum_law(nucleation = 1e9, barrier = 27.0, growth = 1e-6, reference_size = 2e-6)
        built = reactor(initial, law)
        weights = MultiphaseReactors.equation_weights(built)
        L = built.layout
        @test weights[only(L.solid_count)] ≈ π / 6 * 2e-6^3 / volume
        @test all(==(1), weights[setdiff(eachindex(weights), L.solid_count)])
        @test built.initial[only(L.solid_count)] == 0
        # The reference size only scales an equation: from 0.1 to 10 µm the results do not
        # change, in the amount, in the number of crystals and in the time of half
        # precipitation.
        duration = 3e4
        outcomes = map((1e-7, 1e-6, 1e-5)) do size
            scaled = gypsum_law(nucleation = 1e12, barrier = 27.0, growth = 1e-5, reference_size = size)
            simulation = simulate(reactor(mixture(0.1), scaled), (0.0, duration))
            final = solid_amount(simulation, "Gypsum", duration)
            (final, crystal_count(simulation, "Gypsum", duration), solid_amount(simulation, "Gypsum", 600.0),
                crossing(t -> solid_amount(simulation, "Gypsum", t), final / 2, 0.0, duration), simulation.element_error)
        end
        for other in outcomes[[1, 3]], k in 1:4
            @test other[k] ≈ outcomes[2][k] rtol = 1e-4
        end
        @test all(outcome -> outcome[5] < 1e-12, outcomes)
        # The law that keeps a solid at equilibrium is not weighted and keeps its relative
        # number of particles.
        solids = [mineral_solid(system, "Gypsum")]
        plain = ReactorModel(system, model, initial; solids, reactions = [precipitation(system, solids,
            "Gypsum", fast_equilibrium(nu, ln_k; ions = 2, k = 1e-2))])
        @test all(==(1), MultiphaseReactors.equation_weights(plain))
        @test plain.initial[only(plain.layout.solid_count)] == 1
    end

    @testset "solid solution" begin
        # (Ba,Sr)SO4: one number of crystals for the phase, formed on its total saturation;
        # each end member grows on the surface of the crystals at its own rate.
        sulfates = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Ba+2", "Sr+2", "Na+", "Cl-"];
            minerals = ["Barite", "Celestite"], solvent = "H2O")
        sulfate_model = activity_model(:bdot, DB, sulfates)
        members = ["Barite", "Celestite"]
        brine(; water = 1.0, barium = 1e-4) = speciate(SpeciationProblem(sulfates, sulfate_model,
            solution_recipe(sulfates; water_mass = water,
                recipe = Dict("BaCl2" => barium, "SrCl2" => 5e-3, "Na2SO4" => 5e-3)); temperature = T))
        function phase_reactor(initial; amounts = (0.0, 0.0), options...)
            solids = [mineral_solid(sulfates, "Barite"; amount = amounts[1]),
                mineral_solid(sulfates, "Celestite"; amount = amounts[2])]
            phase = SolidSolution(sulfates, solids, "(Ba,Sr)SO4", members, T; ions = 2, options...)
            return ReactorModel(sulfates, sulfate_model, initial; solids, solid_solutions = [phase])
        end
        initial = brine()
        @test total_saturation(initial, members) > 10
        volumes = [mineral_solid(sulfates, name).molar_volume for name in members]

        # Closed reactor: the equilibrium of the solid solution (Lippmann), the same as
        # with the law that has a threshold and a delay.
        duration = 1e6
        simulation = simulate(phase_reactor(initial; nucleation = 1e12, barrier = 27.0, growth = 1e-5), (0.0, duration))
        final = aqueous_state(simulation, duration)
        x = last.(phase_composition(simulation, "(Ba,Sr)SO4", duration))
        a_B, a_C, a_A = (activity(final, name) for name in ("Ba+2", "Sr+2", "SO4-2"))
        K_B, K_C = (10^logk(sulfates.logk_minerals[i], T) for i in 1:2)
        @test a_A * (a_B + a_C) ≈ K_B * x[1] + K_C * x[2] rtol = 1e-3
        @test total_saturation(final, members) ≈ 1 rtol = 1e-3
        reference = simulate(phase_reactor(initial; k = 1e-2), (0.0, duration))
        @test phase_amount(simulation, "(Ba,Sr)SO4", duration) ≈ phase_amount(reference, "(Ba,Sr)SO4", duration) rtol = 1e-3
        @test x ≈ last.(phase_composition(reference, "(Ba,Sr)SO4", duration)) rtol = 1e-2
        @test crystal_count(simulation, "(Ba,Sr)SO4", duration) > 0
        @test simulation.element_error < 1e-12 && simulation.charge_error < 1e-12
        @test [(e.kind, e.name, e.time) for e in simulation.events] == [(:appearance, "(Ba,Sr)SO4", 0.0)]
        built = simulation.model
        @test count(!=(1), MultiphaseReactors.equation_weights(built)) == 1      # one number of crystals for the phase
        @test_throws ArgumentError crystal_count(reference, "(Ba,Sr)SO4", duration)

        # Nucleation alone at constant supersaturation: N = J(Ω_tot) W t, and nuclei with
        # the composition of the nucleus of the phase.
        water = 1e3
        large = brine(; water)
        alone = @test_logs (:warn, r"is the mass of its nuclei") match_mode = :any simulate(
            phase_reactor(large; nucleation = 1e9, barrier = 27.0, growth = 0.0), (0.0, 1000.0))
        ratios = [exp(MultiphaseReactors.ln_saturation(law.nu, law.ln_k, large.ln_activities)) for law in only(alone.model.phases).laws]
        J = 1e9 * exp(-27.0 / log(sum(ratios))^2)
        fractions = ratios ./ sum(ratios)
        nucleus = π / 6 * 1e-9^3 / sum(fractions .* volumes)
        @test crystal_count(alone, "(Ba,Sr)SO4", 1000.0) ≈ J * water * 1000.0 rtol = 1e-6
        @test solid_amounts(alone, 1000.0) ≈ fractions .* nucleus .* J .* water .* 1000.0 rtol = 1e-5

        # Seeds below saturation: the phase dissolves and its crystals disappear with it.
        dilute = speciate(SpeciationProblem(sulfates, sulfate_model,
            solution_recipe(sulfates; recipe = Dict("BaCl2" => 1e-9, "SrCl2" => 1e-5, "Na2SO4" => 1e-5)); temperature = T))
        @test total_saturation(dilute, members) < 0.1
        seeds = (2e-7, 2e-5)
        number = sum(seeds .* volumes) / (π / 6 * 5e-6^3)
        gone = simulate(phase_reactor(dilute; amounts = seeds, nucleation = 1e12, barrier = 27.0, growth = 1e-5,
                crystals = number), (0.0, 1e5))
        @test [(e.kind, e.name) for e in gone.events] == [(:exhaustion, "(Ba,Sr)SO4")]
        @test crystal_count(gone, "(Ba,Sr)SO4", 0.0) ≈ number
        @test crystal_count(gone, "(Ba,Sr)SO4", 1e5) == 0
        @test phase_amount(gone, "(Ba,Sr)SO4", 1e5) == 0
        @test gone.element_error < 1e-10

        # What the phase refuses.
        solids = [mineral_solid(sulfates, "Barite"), mineral_solid(sulfates, "Celestite")]
        @test_throws ArgumentError SolidSolution(sulfates, solids, "both", members, T; ions = 2, k = 1e-2, growth = 1e-5,
            nucleation = 1e9, barrier = 27.0)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "none", members, T; ions = 2)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "delay", members, T; ions = 2, growth = 1e-5,
            nucleation = 1e9, barrier = 27.0, omega_critical = 3)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "seeds", members, T; ions = 2, growth = 1e-5,
            nucleation = 1e9, barrier = 27.0, crystals = 1e6)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "option", members, T; ions = 2, k = 1e-2, nucleation = 1e9)
    end
end
