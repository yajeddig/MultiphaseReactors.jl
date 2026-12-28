# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset verbose = true "Biology" begin
    T = 315.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3"]; solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    components = species_names(system.components)
    ferrous, ferric = findfirst(==("Fe+2"), components), findfirst(==("Fe+3"), components)
    initial = speciate(SpeciationProblem(system, model, solution_recipe(system;
            recipe = Dict("FeSO4" => 0.02, "Fe2(SO4)3" => 0.001), pH = 1.6, adjust_with = "H2SO4");
        temperature = T))
    total(u, c) = u[c]
    oxidation = Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0, "H2O" => 0.5)

    @testset "specific growth rate, by hand" begin
        context(fe2, fe3) = RateContext(Float64[], Float64[], 2.0, T, 0.0, 0.0, Float64[3.0],
            [0.0, 0.0, 0.0, fe2, fe3])
        plain = MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 1e-3, yield = 5.0)
        # S = 0.004 mol / 2 kg = 0.002 mol/kg
        @test specific_growth_rate(plain, context(0.004, 0.0)) ≈ 0.01 * 0.002 / (1e-3 + 0.002)
        @test specific_growth_rate(plain, context(0.0, 0.1)) == 0
        @test specific_growth_rate(plain, context(-1e-12, 0.0)) == 0      # noise below zero
        inhibited = MonodPirt([ferrous], [ferric]; mu_max = 0.01, half_saturation = 1e-3,
            yield = 5.0, inhibition = 0.05)
        @test specific_growth_rate(inhibited, context(0.004, 0.2)) ≈
              0.01 * 0.002 / (1e-3 + 0.002 * (1 + 0.1 / 0.05))
        limited = MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 1e-3, yield = 5.0,
            oxygen = 2e-4, oxygen_half_saturation = 6e-4)
        @test specific_growth_rate(limited, context(0.004, 0.0)) ≈
              specific_growth_rate(plain, context(0.004, 0.0)) * 0.25
        warm = MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 1e-3, yield = 5.0,
            activation_energy = 50e3, reference_temperature = 298.15)
        @test specific_growth_rate(warm, context(0.004, 0.0)) ≈
              specific_growth_rate(plain, context(0.004, 0.0)) * arrhenius(1.0, 50e3, 298.15, T)
        # Pirt: growth and maintenance; net growth with decay. Biomass: 3 units. The
        # maintenance follows the saturation of the substrate: 0.002 / (0.001 + 0.002).
        pirt = MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 1e-3, yield = 5.0,
            maintenance = 2e-4, decay = 1e-3)
        mu = specific_growth_rate(pirt, context(0.004, 0.0))
        @test MultiphaseReactors.maintenance_uptake(pirt, context(0.004, 0.0)) ≈ 2e-4 * 2 / 3
        @test rate(BioOxidationRate(pirt, 1), context(0.004, 0.0)) ≈ (mu / 5.0 + 2e-4 * 2 / 3) * 3.0
        @test rate(BiomassGrowthRate(pirt, 1), context(0.004, 0.0)) ≈ (mu - 1e-3) * 3.0
        profile = BiomassProfile([0.0, 10.0], [1.0, 3.0])
        @test rate(BioOxidationRate(pirt, profile), context(0.004, 0.0)) ≈ (mu / 5.0 + 2e-4 * 2 / 3) * 1.0
        # Nothing is consumed without substrate, and the maintenance of Pirt is reached
        # far above the half-saturation. The product does not inhibit the maintenance.
        @test rate(BioOxidationRate(pirt, 1), context(0.0, 0.1)) == 0
        @test rate(BioOxidationRate(pirt, 1), context(-1e-12, 0.0)) == 0
        @test MultiphaseReactors.maintenance_uptake(pirt, context(2000.0, 0.0)) ≈ 2e-4 rtol = 2e-6
        inhibited_pirt = MonodPirt([ferrous], [ferric]; mu_max = 0.01, half_saturation = 1e-3,
            yield = 5.0, inhibition = 0.05, maintenance = 2e-4)
        @test MultiphaseReactors.maintenance_uptake(inhibited_pirt, context(0.004, 0.2)) ≈ 2e-4 * 2 / 3
        # Without maintenance the rate is the one of the growth, bit for bit.
        @test rate(BioOxidationRate(plain, 1), context(0.004, 0.0)) ===
              specific_growth_rate(plain, context(0.004, 0.0)) / 5.0 * 3.0
        @test profile(-1.0) == 1 && profile(5.0) == 2 && profile(20.0) == 3
        @test_throws ArgumentError BiomassProfile([0.0, 0.0], [1.0, 2.0])
        @test_throws ArgumentError BiomassProfile([0.0, 1.0], [1.0, -2.0])
        @test_throws ArgumentError MonodPirt(Int[]; mu_max = 0.01, half_saturation = 1e-3, yield = 5.0)
        @test_throws ArgumentError MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 0.0, yield = 5.0)
        @test_throws ArgumentError MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 1e-3,
            yield = 5.0, inhibition = 0.05)
    end

    @testset "oxygen at saturation from the database" begin
        # Henry's law with the constant of O2(g) in the database, in bar.
        pressure = 0.2095 * 1.01325
        gas = DB.gases["O2(g)"]
        @test gas_solubility(DB, "O2(g)", 298.15; partial_pressure = pressure) ≈
              10^logk(gas.logk, 298.15) * pressure
        @test gas_solubility(DB, "O2(g)", 298.15; partial_pressure = pressure) ≈ 2.68e-4 rtol = 0.01
        # Less soluble when warmer.
        @test gas_solubility(DB, "O2(g)", 328.15; partial_pressure = pressure) <
              gas_solubility(DB, "O2(g)", 298.15; partial_pressure = pressure)
        @test_throws ArgumentError gas_solubility(DB, "Unobtainium(g)", 298.15; partial_pressure = 1.0)
        @test_throws ArgumentError gas_solubility(DB, "O2(g)", 298.15; partial_pressure = -1.0)
    end

    @testset "Monod growth in a batch, analytical solution" begin
        # Without maintenance, decay or inhibition: X = X0 + Y (S0 - S), and
        #   μ_max t = (1 + a) ln(X / X0) - a ln(S / S0),  a = K_s Y / (X0 + Y S0)
        # The test reaction forms no water, so that the mass of solvent stays constant
        # and the molality is the amount (1 kg of water at the start).
        kinetics = MonodPirt([ferrous]; mu_max = 5e-3, half_saturation = 2e-3, yield = 4.0)
        X0 = 0.01
        solids = [biomass_solid(system; amount = X0)]
        reactions = biological_oxidation(system, solids,
            Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0), kinetics)
        @test [r.name for r in reactions] == ["biological oxidation", "biological oxidation: growth"]
        reactor = ReactorModel(system, model, initial; solids, reactions)
        # The comparison stops before the substrate is exhausted (about 930 time units):
        # the component is then frozen, and the logarithm of a vanishing amount amplifies
        # the errors of the integration.
        simulation = simulate(reactor, (0.0, 600.0); reltol = 1e-10, abstol = 1e-13,
            saveat = 100.0:100.0:600.0)
        L = reactor.layout
        water = initial.water_mass
        S0 = initial.totals[ferrous] / water
        a = kinetics.half_saturation * kinetics.yield / (X0 + kinetics.yield * S0 * water)
        for (t, u) in zip(simulation.solution.t, simulation.solution.u)
            S, X = u[ferrous] / water, u[L.solid_amount[1]]
            @test X ≈ X0 + kinetics.yield * (S0 - S) * water rtol = 1e-9
            @test ((1 + a) * log(X / X0) - a * log(S / S0)) / kinetics.mu_max ≈ t rtol = 1e-6
        end
        # A large part of the substrate is consumed at the end, and the balances close.
        @test simulation.solution.u[end][ferrous] < 0.7 * initial.totals[ferrous]
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8
    end

    @testset "maintenance and decay" begin
        # No growth: the biomass decays exponentially and only the maintenance consumes,
        # m_s S / (K_s + S) per unit of biomass. With X = X0 exp(-k_d t) the substrate
        # follows an implicit solution, found here by bisection:
        #   K_s ln(S / S0) + S - S0 = -m_s X0 (1 - exp(-k_d t)) / (k_d W)
        # The reaction is written without water: the mass of solvent stays that of the start.
        K, m, kd, X0 = 2e-3, 5e-4, 2e-3, 0.05
        kinetics = MonodPirt([ferrous]; mu_max = 0.0, half_saturation = K, yield = 4.0,
            maintenance = m, decay = kd)
        solids = [biomass_solid(system; amount = X0)]
        reactor = ReactorModel(system, model, initial; solids, reactions = biological_oxidation(system, solids,
            Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0), kinetics))
        water, S0 = initial.water_mass, initial.totals[ferrous] / initial.water_mass
        function left(t)
            served = m * X0 * (1 - exp(-kd * t)) / (kd * water)
            low, high = 0.0, S0
            for _ in 1:200
                S = (low + high) / 2
                K * log(S / S0) + S - S0 + served > 0 ? (high = S) : (low = S)
            end
            return (low + high) / 2
        end
        duration = 1000.0
        simulation = simulate(reactor, (0.0, duration); reltol = 1e-10, abstol = 1e-13)
        for t in (100.0, 500.0, duration)
            @test solid_amount(simulation, "Biomass", t) ≈ X0 * exp(-kd * t) rtol = 1e-6
            @test extent(simulation, "biological oxidation", t) ≈ water * (S0 - left(t)) rtol = 1e-6
        end
        # Nearly half of the substrate is consumed, at a saturation that falls from 0.91 to
        # 0.84: an eighth less than a maintenance that would not depend on the substrate.
        @test 0.45 < 1 - left(duration) / S0 < 0.5
        @test extent(simulation, "biological oxidation", duration) ≈
              0.88 * m * X0 * (1 - exp(-kd * duration)) / kd rtol = 0.01
        @test simulation.element_error < 1e-8

        # With the oxygen of the reaction: it is counted as an input, and the element
        # balance closes.
        reactor = ReactorModel(system, model, initial; solids,
            reactions = biological_oxidation(system, solids, oxidation, kinetics))
        simulation = simulate(reactor, (0.0, duration); reltol = 1e-9, abstol = 1e-12)
        @test simulation.element_error < 1e-8
        oxygen = findfirst(==("O"), system.elements)
        @test simulation.solution.u[end][reactor.layout.inputs[oxygen]] ≈
              0.5 * extent(simulation, "biological oxidation", duration) rtol = 1e-9
    end

    @testset "maintenance above what a feed brings" begin
        # A substrate consumed to the end by the maintenance of an imposed biomass, then
        # brought again by a feed at a rate below what the maintenance asks for. The
        # substrate is frozen when it vanishes and released as a trace when the feed
        # starts: a maintenance that did not depend on the substrate emptied that trace in
        # 1e-11 time unit, and the integration stopped (seen on example 7). Limited by the
        # substrate, the uptake follows what is there, and the substrate settles where the
        # feed balances it:
        #   D (S_in - S) = a S / (K_s + S),   a = m_s X / W
        K, m, X, τ, start = 2e-3, 1e-2, 0.01, 500.0, 1000.0
        water, inlet = initial.water_mass, initial.totals[ferrous] / initial.water_mass
        D, a = 1 / τ, m * X / water
        @test D * inlet < a
        kinetics = MonodPirt([ferrous]; mu_max = 0.0, half_saturation = K, yield = 4.0, maintenance = m)
        reactions = biological_oxidation(system, SolidPhase[], Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0),
            kinetics; biomass = BiomassProfile([0.0], [X]))
        reactor = ReactorModel(system, model, initial; reactions,
            feeds = [Feed(initial.totals ./ water, [start], [water / τ])], outflow = Outflow([start], [D]))
        simulation = simulate(reactor, (0.0, start + 30τ); reltol = 1e-9, abstol = 1e-12)
        @test [(e.kind, e.name) for e in simulation.events] == [(:freeze, "Fe+2"), (:release, "Fe+2")]
        @test simulation.events[1].time < start
        @test simulation.events[2].time == start
        b = a + D * K - D * inlet
        steady = (-b + sqrt(b^2 + 4 * D^2 * inlet * K)) / (2D)
        state = aqueous_state(simulation, start + 30τ)
        @test state.totals[ferrous] / state.water_mass ≈ steady rtol = 1e-6
        @test steady < K
        @test simulation.element_error < 1e-8
    end

    @testset "continuous reactor: substrate of a steady state, washout" begin
        # A reactor fed with the solution of the start and withdrawn at the dilution rate
        # D keeps its biomass when the cells grow as fast as they leave and die:
        #   μ = D + k_d   =>   S = K_s (D + k_d) / (μ_max - D - k_d)   if μ_max > D + k_d
        # whatever the yield and the maintenance, which set the biomass per kg of water:
        #   X = D (S_in - S) / ((D + k_d) / Y + m_s S / (K_s + S))
        # The test reaction forms no water: the mass of solvent stays that of the start.
        τ, K, Y = 100.0, 2e-3, 4.0
        D, water = 1 / τ, initial.water_mass
        liquor = initial.totals ./ water
        inlet = liquor[ferrous]
        function continuous(; mu_max, decay = 0.0, maintenance = 0.0, duration = 60τ)
            kinetics = MonodPirt([ferrous]; mu_max, half_saturation = K, yield = Y, maintenance, decay)
            solids = [biomass_solid(system; amount = 0.02)]
            reactor = ReactorModel(system, model, initial; solids,
                reactions = biological_oxidation(system, solids,
                    Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0), kinetics),
                feeds = [Feed(liquor, water / τ)], outflow = Outflow(D))
            return simulate(reactor, (0.0, duration); reltol = 1e-10, abstol = 1e-13)
        end
        function substrate(simulation, t)
            state = aqueous_state(simulation, t)
            return state.totals[ferrous] / state.water_mass
        end
        for (decay, maintenance) in ((0.0, 0.0), (5e-3, 0.0), (0.0, 1e-3), (5e-3, 1e-3))
            simulation = continuous(; mu_max = 0.05, decay, maintenance)
            S = K * (D + decay) / (0.05 - D - decay)
            @test substrate(simulation, 60τ) ≈ S rtol = 1e-6
            @test solid_amount(simulation, "Biomass", 60τ) ≈
                  D * (inlet - S) * water / ((D + decay) / Y + maintenance * S / (K + S)) rtol = 1e-6
            @test simulation.element_error < 1e-8
        end
        # A growth rate between D and D + k_d: a steady state without the decay, a washout
        # with it, at the rate μ(S_in) - k_d - D once the substrate is that of the feed.
        @test substrate(continuous(; mu_max = 0.012, duration = 200τ), 200τ) ≈ K * D / (0.012 - D) rtol = 1e-6
        simulation = continuous(; mu_max = 0.012, decay = 5e-3, duration = 40τ)
        net = 0.012 * inlet / (K + inlet) - 5e-3 - D
        @test net < 0
        @test solid_amount(simulation, "Biomass", 40τ) / solid_amount(simulation, "Biomass", 20τ) ≈ exp(net * 20τ) rtol = 1e-3
        @test substrate(simulation, 40τ) ≈ inlet rtol = 1e-5
    end

    @testset "imposed biomass profile" begin
        # Biomass doubling linearly over the run, substrate far above K_s: the rate
        # follows the profile, μ_max X(t) / Y.
        kinetics = MonodPirt([ferrous]; mu_max = 2e-3, half_saturation = 1e-7, yield = 4.0)
        profile = BiomassProfile([0.0, 100.0], [0.01, 0.02])
        reactions = biological_oxidation(system, SolidPhase[], oxidation, kinetics; biomass = profile)
        @test length(reactions) == 1
        reactor = ReactorModel(system, model, initial; reactions)
        simulation = simulate(reactor, (0.0, 100.0); reltol = 1e-9, abstol = 1e-12)
        @test extent(simulation, "biological oxidation", 100.0) ≈ 2e-3 / 4.0 * 0.015 * 100 rtol = 1e-4
        @test simulation.element_error < 1e-8
        @test_throws ArgumentError biological_oxidation(system, SolidPhase[], oxidation, kinetics)
        @test_throws ArgumentError biological_oxidation(system, SolidPhase[],
            Dict("Fe+2" => 1.0, "Fe+3" => -1.0, "H+" => 1.0), kinetics; biomass = profile)
    end
end
