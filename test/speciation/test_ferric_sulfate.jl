# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset verbose = true "Ferric sulfate complexes" begin
    # Thermoddem writes FeHSO4+2 from Fe+3, SO4-2 and H+ with log K = 2.48, the value that
    # the PHREEQC databases give for Fe+3 + HSO4- (4.468 on the reaction of Thermoddem),
    # and has no Fe(SO4)2-. Both are corrected from the configuration file.
    correction = """
        extra_species:
          - name: Fe(SO4)2-
            reaction: "Fe+3 + 2 SO4-2 = Fe(SO4)2-"
            log_k: 5.38
            delta_h: 19246.4          # 4.60 kcal/mol
            source: "phreeqc.dat (Fe+3 + 2 SO4-2 = Fe(SO4)2-)"
        logk_overrides:
          - species: FeHSO4+2
            reaction: "Fe+3 + HSO4- = FeHSO4+2"
            log_k: 2.48
            source: "phreeqc.dat and wateq4f.dat"
        """
    solution(pH; T = 298.15, extra = "") = load_text("""
        temperature: $T
        components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]
        redox_couple: [Fe+3, Fe+2]
        solids: [{name: Jarosite(K)}]
        solution:
          recipe: {FeSO4: 0.02, Fe2(SO4)3: 0.01, K2SO4: 0.01}
          pH: {target: $pH, adjust_with: H2SO4}
        """ * extra)
    fraction(config, state, name) = (i = findfirst(==(name), species_names(aqueous_species(config.system)));
        i === nothing ? 0.0 : state.molalities[i] / 0.02)

    @testset "species added from the configuration" begin
        config = solution(1.7; extra = correction)
        system = config.system
        added = system.secondary[end]
        @test added.name == "Fe(SO4)2-" && added.charge == -1
        @test Dict(added.elements) == Dict("Fe" => 1.0, "S" => 2.0, "O" => 8.0)
        @test added.molar_mass ≈ 55.845 + 2 * 96.06 rtol = 1e-3
        # Dissociation constant stored: -5.38 at 25 degC, and the van 't Hoff equation.
        @test logk(system.logk_secondary[end], 298.15) ≈ -5.38
        @test logk(system.logk_secondary[end], 328.15) ≈
              -5.38 - 19246.4 / (8.31446261815324 * log(10)) * (1 / 298.15 - 1 / 328.15)
        complex = findfirst(s -> s.name == "FeHSO4+2", system.secondary)
        bisulfate = findfirst(s -> s.name == "HSO4-", system.secondary)
        # Fe+3 + HSO4- = FeHSO4+2 is combined with the HSO4- of the system.
        @test logk(system.logk_secondary[complex], 298.15) ≈
              -(2.48 - logk(system.logk_secondary[bisulfate], 298.15))
        @test logk(system.logk_secondary[complex], 298.15) ≈ -4.468 atol = 0.01
        @test only(config.overrides).database_value ≈ -2.48 atol = 0.01
        # Without the correction the species is absent and the database value is used.
        raw = solution(1.7)
        @test !any(s -> s.name == "Fe(SO4)2-", raw.system.secondary)
        state = initial_state(config)
        @test state.residual < 1e-9
        @test sum(fraction(config, state, s.name) * abs(config.system.nu_secondary[i, 5])
                  for (i, s) in enumerate(config.system.secondary)) + fraction(config, state, "Fe+3") ≈ 1 rtol = 1e-8

        base = raw.system
        @test_throws ArgumentError add_species(base, "X", ["Fe+3" => 1, "SO4-2" => 2], 5.38; source = "")
        # A reaction given as a list of components is read as a formation: warned before the refusal.
        @test_logs (:warn, r"a reaction given as a list of components is read as its formation") match_mode = :any (@test_throws ArgumentError add_species(base, "X", ["Cu+2" => 1], 1.0; source = "test"))
        @test_throws ArgumentError add_species(base, "FeSO4+", ["Fe+3" => 1, "SO4-2" => 1], 4.0; source = "test")
        @test_logs (:warn, r"a reaction given as a list of components is read as its formation") match_mode = :any (@test_throws ArgumentError add_species(base, "X", Pair{String,Float64}[], 1.0; source = "test"))
        @test_throws ArgumentError solution(1.7; extra = replace(correction, "log_k: 5.38" => "logk: 5.38"))
        @test_throws ArgumentError solution(1.7; extra = replace(correction,
            "source: \"phreeqc.dat (Fe+3 + 2 SO4-2 = Fe(SO4)2-)\"" => "ion_size: 4.0"))
        # A reaction that does not give the composition of the species is refused.
        @test_throws ArgumentError solution(1.7; extra = replace(correction, "= FeHSO4+2\"" => "+ H+ = FeHSO4+2\""))
        @test_throws ArgumentError solution(1.7; extra = replace(correction, "= FeHSO4+2\"" => "= FeSO4+\""))
        @test_throws ArgumentError solution(1.7; extra = replace(correction, "Fe+3 + 2 SO4-2 = Fe(SO4)2-\"" => "Fe+3 + 2 SO4-2 = FeSO4+\""))
        # Terms of a reaction written explicitly.
        @test parse_equation("Fe+3 + 2 SO4-2 = Fe(SO4)2-") == ["Fe+3" => -1.0, "SO4-2" => -2.0, "Fe(SO4)2-" => 1.0]
        @test parse_equation("Jarosite(H) + 5 H+ = 3 Fe+3 + 2 SO4-2 + 7 H2O")[2] == ("H+" => -5.0)
        @test parse_equation("0.5 A + B = B + C") == ["A" => -0.5, "C" => 1.0]
        @test_throws ArgumentError parse_equation("A + B")
        @test_throws ArgumentError parse_equation("two A = B")
        @test_throws ArgumentError parse_equation("2 A x = B")
        nu, value, enthalpy = reaction_constant(base, "Fe(SO4)2-", "Fe(SO4)2- = Fe+3 + 2 SO4-2", -5.38; delta_h = -19246.4)
        @test nu == [0.0, 0.0, 2.0, 0.0, 1.0, 0.0] && value ≈ -5.38 && enthalpy ≈ -19246.4
        doubled = reaction_constant(base, "Fe(SO4)2-", "2 Fe+3 + 4 SO4-2 = 2 Fe(SO4)2-", 10.76)
        @test doubled[1] == nu && doubled[2] ≈ -5.38 && doubled[3] === nothing
        @test_throws ArgumentError reaction_constant(base, "Fe(SO4)2-", "Fe+3 + 2 SO4-2 = FeSO4+", 5.38)
        @test_throws ArgumentError reaction_constant(base, "Fe(SO4)2-", "Cu+2 + 2 SO4-2 = Fe(SO4)2-", 5.38)
        # The former forms still load, with a warning: a constant without its reaction,
        # and a reaction given as a list of components.
        old = replace(correction, "    reaction: \"Fe+3 + HSO4- = FeHSO4+2\"\n" => "")
        @test old != correction
        legacy = @test_logs (:warn, r"without its reaction") match_mode = :any solution(1.7; extra = old)
        @test logk(legacy.system.logk_secondary[complex], 298.15) ≈ 2.48
        listed = @test_logs (:warn, r"list of components") match_mode = :any add_species(base, "Fe(SO4)2-",
            ["Fe+3" => 1, "SO4-2" => 2], 5.38; source = "test", delta_h = 19246.4)
        @test logk(listed.logk_secondary[end], 328.15) ≈ logk(system.logk_secondary[end], 328.15)
    end

    @testset "speciation against phreeqc.dat" begin
        # Two sets of constants and two activity models (B-dot here, Davies and extended
        # Debye-Hueckel in phreeqc.dat): the constant of FeSO4+ and the activity
        # coefficients still differ. Tolerances: 13 points on the share of a complex, 1 point
        # on free Fe+3, 5 % on the sulfate needed to reach the pH, 10 mV on the potential.
        # Without the correction FeSO4+ holds 96 % of the ferric iron instead of 52 to 72 %.
        reference = TOML.parsefile(joinpath(@__DIR__, "..", "fixtures", "phreeqc", "fe3_sulfate_phreeqc_dat.toml"))
        for expected in reference["state"]
            config = solution(expected["pH"]; extra = correction)
            state = initial_state(config)
            share(name) = expected["molality"][name] / expected["ferric"]
            for name in ("FeSO4+", "FeHSO4+2", "Fe(SO4)2-")
                @test fraction(config, state, name) ≈ share(name) atol = 0.13
            end
            @test fraction(config, state, "Fe+3") ≈ share("Fe+3") atol = 0.01
            sulfate = state.totals[3] / state.water_mass
            @test sulfate ≈ expected["sulfate"] rtol = 0.05
            nernst = 0.770 + 0.05916 * (expected["log_activity_ferric"] - expected["log_activity_ferrous"])
            @test Eh(state, config.redox_couple) ≈ nernst atol = 0.010
            uncorrected = solution(expected["pH"])
            @test fraction(uncorrected, initial_state(uncorrected), "FeSO4+") > 0.95
            @test abs(fraction(config, state, "FeSO4+") - share("FeSO4+")) <
                  abs(fraction(uncorrected, initial_state(uncorrected), "FeSO4+") - share("FeSO4+"))
        end
    end

    @testset "effect at 55 degC" begin
        # More of the ferric iron is complexed: lower activity of Fe+3, lower potential and
        # lower saturation of the jarosite.
        for pH in (1.7, 1.0)
            raw, corrected = solution(pH; T = 328.15), solution(pH; T = 328.15, extra = correction)
            before, after = initial_state(raw), initial_state(corrected)
            @test Eh(after, corrected.redox_couple) < Eh(before, raw.redox_couple) - 0.005
            @test only(saturation_indices(after)) < only(saturation_indices(before)) - 0.3
        end
    end
end
