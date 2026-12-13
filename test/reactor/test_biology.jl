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
        # Pirt: growth and maintenance; net growth with decay. Biomass: 3 units.
        pirt = MonodPirt([ferrous]; mu_max = 0.01, half_saturation = 1e-3, yield = 5.0,
            maintenance = 2e-4, decay = 1e-3)
        mu = specific_growth_rate(pirt, context(0.004, 0.0))
        @test rate(BioOxidationRate(pirt, 1), context(0.004, 0.0)) ≈ (mu / 5.0 + 2e-4) * 3.0
        @test rate(BiomassGrowthRate(pirt, 1), context(0.004, 0.0)) ≈ (mu - 1e-3) * 3.0
        profile = BiomassProfile([0.0, 10.0], [1.0, 3.0])
        @test rate(BioOxidationRate(pirt, profile), context(0.004, 0.0)) ≈ (mu / 5.0 + 2e-4) * 1.0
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
        # No growth: the biomass decays exponentially and only maintenance consumes.
        kinetics = MonodPirt([ferrous]; mu_max = 0.0, half_saturation = 2e-3, yield = 4.0,
            maintenance = 1e-4, decay = 2e-3)
        solids = [biomass_solid(system; amount = 0.05)]
        reactor = ReactorModel(system, model, initial; solids,
            reactions = biological_oxidation(system, solids, oxidation, kinetics))
        duration = 1000.0
        simulation = simulate(reactor, (0.0, duration); reltol = 1e-9, abstol = 1e-12)
        @test solid_amount(simulation, "Biomass", duration) ≈ 0.05 * exp(-2e-3 * duration) rtol = 1e-6
        @test extent(simulation, "biological oxidation", duration) ≈
              1e-4 * 0.05 * (1 - exp(-2e-3 * duration)) / 2e-3 rtol = 1e-6
        # The oxygen consumed is counted as an input: the element balance closes.
        @test simulation.element_error < 1e-8
        oxygen = findfirst(==("O"), system.elements)
        @test simulation.solution.u[end][reactor.layout.inputs[oxygen]] ≈
              0.5 * extent(simulation, "biological oxidation", duration) rtol = 1e-9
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
