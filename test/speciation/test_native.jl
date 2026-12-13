# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "Native speciation engine" begin
    components = ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+"]
    system = ChemicalSystem(DB, components; minerals = ["Jarosite(K)"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    nc = length(components)
    # mol per kg of water: H2SO4 0.1, FeSO4 0.05, Fe2(SO4)3 0.01, K2SO4 0.005
    totals = [0.0, 0.2, 0.185, 0.05, 0.02, 0.01]
    state = speciate(SpeciationProblem(system, model, totals; water_mass = 1.0))

    @testset "equations are satisfied" begin
        @test state.residual < 1e-11
        m = state.molalities
        ln_a = state.ln_activities
        # Mass balance of each component.
        stoichiometry = [MultiphaseReactors.I(nc); system.nu_secondary]
        for c in 2:nc
            @test sum(stoichiometry[:, c] .* m) ≈ totals[c] rtol = 1e-10
        end
        # Mass action law of each secondary species.
        for (i, k) in enumerate(system.logk_secondary)
            expected = sum(system.nu_secondary[i, :] .* ln_a[1:nc]) - log(10) * logk(k, 298.15)
            @test ln_a[nc+i] ≈ expected atol = 1e-9
        end
        # Activity coefficients are those of the model.
        solutes = copy(m)
        solutes[1] = 0.0
        lnγ = zeros(length(m))
        ln_aw = ln_gamma!(lnγ, model, solutes, charges(aqueous_species(system)), 298.15)
        @test ln_a[1] ≈ ln_aw atol = 1e-12
        @test ln_a[2] ≈ log(m[2]) + lnγ[2] atol = 1e-12
    end

    @testset "derived quantities" begin
        @test 0.5 < pH(state) < 1.5
        @test pH(state) ≈ -log10(activity(state, "H+"))
        @test activity_coefficient(state, "H+") ≈ activity(state, "H+") / molality(state, "H+")
        @test 0 < activity_coefficient(state, "SO4-2") < activity_coefficient(state, "HSO4-") < 1
        @test activity_coefficient(state, "FeSO4") ≈ 1.0
        @test 0.98 < water_activity(state) < 1.0
        @test ionic_strength(state) > 0.1
        @test state.molalities[1] ≈ 1000 / 18.015
        @test abs(charge_imbalance(state)) < 1e-10
        @test saturation_index(state, "Jarosite(K)") == only(saturation_indices(state))
        @test_throws ArgumentError saturation_index(state, "Gypsum")
        @test_throws ArgumentError molality(state, "Cl-")
        @test proton_index(system) == 2
        @test occursin("pH", sprint(show, state))
    end

    @testset "electroneutrality is a consequence, not a constraint" begin
        # A charged set of totals stays charged: the imbalance is visible.
        unbalanced = copy(totals)
        unbalanced[3] -= 0.01
        charged = speciate(SpeciationProblem(system, model, unbalanced; water_mass = 1.0))
        @test total_charge(system, unbalanced) ≈ 0.02
        @test charge_imbalance(charged) > 1e-3
    end

    @testset "unknown mass of water" begin
        # The totals of the first state, solvent included, give back the same state.
        again = speciate(SpeciationProblem(system, model, state.totals))
        @test again.water_mass ≈ 1.0 rtol = 1e-10
        @test again.molalities ≈ state.molalities rtol = 1e-9
        @test state.totals[1] ≈ 1000 / 18.015 + sum(system.nu_secondary[:, 1] .* state.molalities[nc+1:end])
        # Extensive scaling: twice the amounts, twice the water, same molalities.
        doubled = speciate(SpeciationProblem(system, model, 2 .* state.totals))
        @test doubled.water_mass ≈ 2.0 rtol = 1e-10
        @test doubled.molalities ≈ state.molalities rtol = 1e-9
    end

    @testset "absent components" begin
        # No ferric iron and no potassium: their species are absent.
        partial = speciate(SpeciationProblem(system, model, [0.0, 0.2, 0.15, 0.05, 0.0, 0.0];
            water_mass = 1.0))
        @test molality(partial, "Fe+3") == 0.0
        @test molality(partial, "FeSO4+") == 0.0
        @test molality(partial, "K+") == 0.0
        @test molality(partial, "Fe+2") > 0.0
        @test saturation_index(partial, "Jarosite(K)") == -Inf
        @test abs(charge_imbalance(partial)) < 1e-10
        @test_throws ArgumentError speciate(SpeciationProblem(system, model,
            [0.0, 0.2, 0.15, -0.05, 0.0, 0.0]; water_mass = 1.0))
    end

    @testset "pure water" begin
        water = ChemicalSystem(DB, ["H2O", "H+"]; solvent = "H2O")
        for T in (298.15, 333.15)
            neutral = speciate(SpeciationProblem(water, activity_model(:bdot, DB, water),
                [0.0, 0.0]; water_mass = 1.0, temperature = T))
            log_kw = -logk(only(water.logk_secondary), T)
            @test pH(neutral) ≈ -log_kw / 2 atol = 1e-3
            @test molality(neutral, "H+") ≈ molality(neutral, "OH-") rtol = 1e-9
        end
    end

    @testset "models and options" begin
        ideal = speciate(SpeciationProblem(system, Ideal(), totals; water_mass = 1.0))
        @test activity_coefficient(ideal, "SO4-2") ≈ 1.0
        @test water_activity(ideal) == 1.0
        davies = speciate(SpeciationProblem(system, activity_model(:davies, DB, system),
            totals; water_mass = 1.0))
        @test pH(ideal) < pH(davies)
        @test abs(pH(davies) - pH(state)) < 0.1
        # Source of log K.
        hot = speciate(SpeciationProblem(system, model, totals; water_mass = 1.0,
            temperature = 333.15))
        hot_table = speciate(SpeciationProblem(system, model, totals; water_mass = 1.0,
            temperature = 333.15, logk_source = :table))
        @test hot_table.logk_source == :table
        @test 1e-4 < abs(pH(hot) - pH(hot_table)) < 0.05
        # The engine is selected by dispatch.
        problem = SpeciationProblem(system, model, totals; water_mass = 1.0)
        @test speciate(NativeEngine(), problem).molalities == state.molalities
        @test speciate(problem; engine = NativeEngine(tolerance = 1e-8)).residual < 1e-8
        @test_throws ErrorException speciate(problem; engine = NativeEngine(maxiter = 1))
    end

    @testset "invariance under a change of basis" begin
        swapped = change_basis(system, ["H2O", "H+", "HSO4-", "FeSO4", "FeSO4+", "KSO4-"])
        swapped_model = activity_model(:bdot, DB, swapped)
        again = speciate(SpeciationProblem(swapped, swapped_model, state.totals))
        # Same amounts of matter expressed in the new components.
        names = species_names(aqueous_species(system))
        new_names = species_names(aqueous_species(swapped))
        full = [MultiphaseReactors.I(nc); swapped.nu_secondary]
        new_totals = [sum(full[i, c] * state.molalities[findfirst(==(n), names)]
                          for (i, n) in enumerate(new_names) if n != "H2O") for c in 1:nc]
        new_totals[1] += 1000 / 18.015
        again = speciate(SpeciationProblem(swapped, swapped_model, new_totals))
        for (i, name) in enumerate(new_names)
            @test again.molalities[i] ≈ molality(state, name) rtol = 1e-8
        end
        @test pH(again) ≈ pH(state) atol = 1e-9
        @test saturation_indices(again) ≈ saturation_indices(state) atol = 1e-8
    end

    @testset "invalid problems" begin
        no_solvent = ChemicalSystem(DB, components)
        @test_throws ArgumentError SpeciationProblem(no_solvent, model, totals; water_mass = 1.0)
        @test_throws DimensionMismatch SpeciationProblem(system, model, totals[1:3]; water_mass = 1.0)
        @test_throws ArgumentError SpeciationProblem(system, model, totals)       # no water
        @test_throws ArgumentError SpeciationProblem(system, model, totals; water_mass = -1.0)
        @test_throws ArgumentError SpeciationProblem(system, model, totals; water_mass = 1.0, pH = 2.0)
        @test_throws ArgumentError SpeciationProblem(system, model, totals; water_mass = 1.0,
            logk_source = :fit)
    end
end
