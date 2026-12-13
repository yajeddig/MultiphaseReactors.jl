# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "Activity models" begin
    # Species: solvent, a cation, an anion, a divalent anion, a neutral species.
    z = [0.0, 1.0, -1.0, -2.0, 0.0]
    m = [0.0, 0.30, 0.10, 0.10, 0.05]
    sizes = [3.4, 9.0, 3.5, 4.0, 3.4]
    T = 298.15
    strength = 0.5 * (0.30 + 0.10 + 4 * 0.10)

    @testset "ionic strength" begin
        @test ionic_strength(m, z) ≈ strength
        @test ionic_strength(m, z) ≈ 0.4
    end

    @testset "validity limit" begin
        # Each model declares the ionic strength above which it is not reliable.
        @test max_ionic_strength(Ideal()) == Inf
        @test max_ionic_strength(Davies(DB.debye_huckel)) == 0.5
        @test max_ionic_strength(Bdot(DB.debye_huckel, sizes)) == 1.0
    end

    @testset "Ideal" begin
        lnγ = fill(NaN, 5)
        @test ln_gamma!(lnγ, Ideal(), m, z, T) == 0.0
        @test lnγ == zeros(5)
    end

    @testset "Davies, hand calculation" begin
        model = Davies(DB.debye_huckel)
        lnγ = zeros(5)
        ln_aw = ln_gamma!(lnγ, model, m, z, T)
        a = 0.5095
        term = sqrt(strength) / (1 + sqrt(strength)) - 0.3 * strength
        @test lnγ[2] ≈ log(10) * (-a * term) atol = 1e-10
        @test lnγ[3] ≈ lnγ[2] atol = 1e-10
        @test lnγ[4] ≈ log(10) * (-4a * term) atol = 1e-10
        @test lnγ[5] ≈ log(10) * 0.1 * strength atol = 1e-10
        @test ln_aw ≈ log(1 - 0.017 * 0.55) atol = 1e-10
    end

    @testset "B-dot, hand calculation" begin
        model = Bdot(DB.debye_huckel, sizes)
        lnγ = zeros(5)
        ln_aw = ln_gamma!(lnγ, model, m, z, T)
        a, b, bdot = 0.5095, 0.3284, 0.041
        root = sqrt(strength)
        expected(charge, size) =
            log(10) * (-a * charge^2 * root / (1 + size * b * root) + bdot * strength)
        @test lnγ[2] ≈ expected(1, 9.0) atol = 1e-10
        @test lnγ[3] ≈ expected(1, 3.5) atol = 1e-10
        @test lnγ[4] ≈ expected(2, 4.0) atol = 1e-10
        @test lnγ[5] == 0.0                      # neutral species: γ = 1
        @test ln_aw ≈ log(1 - 0.017 * 0.55) atol = 1e-10
        # Numerical value worked out by hand for the cation.
        @test lnγ[2] / log(10) ≈ -0.5095 * 0.6324555320 / (1 + 9 * 0.3284 * 0.6324555320) + 0.0164 atol = 1e-9

        # Temperature dependence through the interpolated parameters (60 degC node).
        ln_gamma!(lnγ, model, m, z, 333.15)
        @test lnγ[4] ≈ log(10) * (-0.545 * 4 * root / (1 + 4.0 * 0.3343 * root) + 0.0438 * strength) atol = 1e-10
    end

    @testset "limits and number types" begin
        model = Bdot(DB.debye_huckel, sizes)
        # Infinite dilution: activity coefficients tend to one.
        dilute = m .* 1e-9
        lnγ = zeros(5)
        ln_aw = ln_gamma!(lnγ, model, dilute, z, T)
        @test maximum(abs, lnγ) < 1e-3
        @test abs(ln_aw) < 1e-9
        # Automatic differentiation goes through the model.
        gradient = MultiphaseReactors.ForwardDiff.gradient(m) do molalities
            buffer = zeros(eltype(molalities), 5)
            ln_gamma!(buffer, model, molalities, z, T)
            buffer[4]
        end
        step = 1e-7
        shifted = copy(m)
        shifted[2] += step
        buffer = zeros(5)
        ln_gamma!(buffer, model, shifted, z, T)
        reference = zeros(5)
        ln_gamma!(reference, model, m, z, T)
        @test gradient[2] ≈ (buffer[4] - reference[4]) / step rtol = 1e-5
    end

    @testset "construction from the database" begin
        system = ChemicalSystem(DB, ["H2O", "H+", "Na+", "Cl-"]; solvent = "H2O")
        @test activity_model(:ideal, DB, system) isa Ideal
        @test activity_model(:davies, DB, system) isa Davies
        model = activity_model(:bdot, DB, system)
        @test model isa Bdot
        @test model.interpolation == :linear
        @test model.ion_size == [s.ion_size for s in aqueous_species(system)]
        @test model.ion_size[2] == 9.0                       # H+
        @test activity_model(:bdot, DB, system; interpolation = :spline).interpolation == :spline
        @test_throws ArgumentError activity_model(:pitzer, DB, system)
        @test_throws ArgumentError activity_model(:bdot, DB, system; interpolation = :cubic)
    end

    @testset "mean activity coefficients of NaCl and KCl at 25 degC" begin
        # Reference: Hamer and Wu (1972), J. Phys. Chem. Ref. Data 1, 1047-1100,
        # doi 10.1063/1.3253108 (NIST).
        # The models are applied to fully dissociated salts. The deviation grows with
        # the molality: it is bounded here and reported in the documentation.
        reference = Dict(
            "Na+" => [(0.1, 0.778), (0.5, 0.681), (1.0, 0.657)],
            "K+" => [(0.1, 0.770), (0.5, 0.649), (1.0, 0.604)],
        )
        # Observed: B-dot within 3 % up to 1 mol/kg; Davies 8 to 13 % at 0.5 mol/kg and
        # 20 to 31 % at 1 mol/kg, beyond its domain.
        tolerance = Dict(:bdot => (0.015, 0.03, 0.03), :davies => (0.02, 0.14, 0.32))
        for cation in ("Na+", "K+")
            system = ChemicalSystem(DB, ["H2O", "H+", cation, "Cl-"]; solvent = "H2O")
            names = species_names(aqueous_species(system))
            i, j = findfirst(==(cation), names), findfirst(==("Cl-"), names)
            charges_ = charges(aqueous_species(system))
            for name in (:bdot, :davies)
                model = activity_model(name, DB, system)
                for (n, (molality_, expected)) in enumerate(reference[cation])
                    molalities = zeros(length(names))
                    molalities[i] = molalities[j] = molality_
                    lnγ = zeros(length(names))
                    ln_gamma!(lnγ, model, molalities, charges_, 298.15)
                    mean = exp((lnγ[i] + lnγ[j]) / 2)
                    @test abs(mean - expected) / expected < tolerance[name][n]
                end
            end
        end
    end
end
