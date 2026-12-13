# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Decimal log of the activity of every derived species, from those of the components.
log_activities(nu, logks, log_a, T) = nu * log_a .- logk.(logks, T)

@testset "Change of basis" begin
    components = ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "NH3"]
    system = ChemicalSystem(DB, components;
        minerals = ["Jarosite(K)", "Jarosite(NH4)"], gases = :all)
    new_components = ["H2O", "OH-", "HSO4-", "FeSO4", "FeOH+2", "KSO4-", "NH4+"]
    swapped = change_basis(system, new_components)

    @testset "structure" begin
        @test species_names(swapped.components) == new_components
        @test issetequal(species_names([swapped.components; swapped.secondary]),
            species_names([system.components; system.secondary]))
        @test species_names(swapped.minerals) == species_names(system.minerals)
        @test swapped.elements == system.elements
        @test check_balances(swapped; atol = 1e-10).charge < 1e-10
    end

    @testset "equilibrium state is invariant" begin
        for T in (298.15, 315.15, 333.15)
            # Arbitrary activities of the original components.
            log_a = [-0.01, -1.7, -1.2, -2.5, -3.1, -1.9, -8.0]
            secondary = Dict(zip(species_names(system.secondary),
                log_activities(system.nu_secondary, system.logk_secondary, log_a, T)))
            reference = merge(Dict(zip(components, log_a)), secondary)

            # Same state seen from the new basis.
            new_log_a = [reference[name] for name in new_components]
            recomputed = log_activities(swapped.nu_secondary, swapped.logk_secondary,
                new_log_a, T)
            for (name, value) in zip(species_names(swapped.secondary), recomputed)
                @test value ≈ reference[name] atol = 1e-10
            end

            # Saturation indices of minerals and gas equilibria are unchanged.
            @test log_activities(swapped.nu_minerals, swapped.logk_minerals, new_log_a, T) ≈
                  log_activities(system.nu_minerals, system.logk_minerals, log_a, T) atol = 1e-10
            @test log_activities(swapped.nu_gases, swapped.logk_gases, new_log_a, T) ≈
                  log_activities(system.nu_gases, system.logk_gases, log_a, T) atol = 1e-10
        end
    end

    @testset "round trip" begin
        back = change_basis(swapped, components)
        @test species_names(back.components) == components
        order = [findfirst(==(n), species_names(back.secondary))
                 for n in species_names(system.secondary)]
        @test back.nu_secondary[order, :] ≈ system.nu_secondary atol = 1e-10
        @test back.nu_minerals ≈ system.nu_minerals atol = 1e-10
        for (i, j) in enumerate(order)
            @test logk(back.logk_secondary[j], 320.0) ≈
                  logk(system.logk_secondary[i], 320.0) atol = 1e-10
        end
        # Identity change.
        same = change_basis(system, components)
        @test same.nu_secondary == system.nu_secondary
    end

    @testset "complex declared as a component" begin
        direct = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "NH4+"];
            minerals = ["Jarosite(K)", "Jarosite(NH4)"], gases = :all)
        @test species_names(direct.components)[end] == "NH4+"
        @test "NH3" ∈ species_names(direct.secondary)
        @test check_balances(direct; atol = 1e-10).elements < 1e-10
        i = findfirst(==("NH3"), species_names(direct.secondary))
        @test direct.nu_secondary[i, :] == [0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0]
        @test logk(direct.logk_secondary[i], 298.15) ≈
              -logk(DB.aqueous["NH4+"].logk, 298.15)
        # NH4-jarosite: K(NH3 form) * K(NH3 + H+ = NH4+).
        @test direct.nu_minerals[2, :] == [6.0, -6.0, 2.0, 0.0, 3.0, 0.0, 1.0]
        @test logk(direct.logk_minerals[2], 298.15) ≈
              logk(DB.minerals["Jarosite(NH4)"].logk, 298.15) -
              logk(DB.aqueous["NH4+"].logk, 298.15)
    end

    @testset "invalid bases" begin
        @test_throws ArgumentError change_basis(system, components[1:end-1])
        @test_throws ArgumentError change_basis(system, [components[1:end-1]; "Cl-"])
        @test_throws ArgumentError change_basis(system, [components[1:end-1]; "H2O"])
        # H2O, H+ and OH- are linearly dependent.
        @test_throws ArgumentError change_basis(system,
            ["H2O", "H+", "OH-", "Fe+2", "Fe+3", "K+", "NH3"])
    end
end
