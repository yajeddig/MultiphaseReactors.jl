# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Write a configuration in a temporary directory and load it.
function load_text(text::AbstractString)
    mktempdir() do dir
        path = joinpath(dir, "config.yaml")
        write(path, text)
        load_config(path)
    end
end

@testset "YAML configuration" begin
    @testset "example 1: Fe-SO4-H2O" begin
        path = joinpath(pkgdir(MultiphaseReactors), "examples", "01_fe_so4_speciation",
            "config.yaml")
        config = load_config(path)
        system = config.system

        # Selected species, shown in the test log when it is verbose.
        show(REPORT, MIME"text/plain"(), config)
        println(REPORT)

        @test config.temperature == 298.15
        @test config.activity_model == :bdot
        @test config.database.version == "V1.10"
        @test species_names(system.components) ==
              ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+", "NH4+", "Ca+2"]
        @test issetequal(species_names(system.secondary), ["NH3", "CaOH+", "CaSO4",
            "Fe(OH)4-", "Fe2(OH)2+4", "FeHSO4+", "FeHSO4+2", "FeO", "FeO+", "FeOH+",
            "FeOH+2", "FeSO4+", "FeSO4", "HFeO2", "HFeO2-", "HSO4-", "KOH", "KSO4-",
            "NaOH", "NaSO4-", "OH-"])
        @test species_names(system.minerals) ==
              ["Gypsum", "Jarosite(K)", "Jarosite(Na)", "Jarosite(NH4)", "Jarosite(H)"]
        @test isempty(system.gases)
        @test check_balances(system).elements < 1e-10

        @test [s.name for s in config.solids] == ["Gypsum", "Jarosite"]
        @test config.solids[1].kind == :database
        @test config.solids[1].molar_mass ≈ 172.172
        @test config.solids[2].kind == :solid_solution
        @test config.solids[2].mixing == :ideal
        @test length(config.solids[2].end_members) == 4
        @test isempty(config.sections)

        # Phase 1 keys: solvent, activity model, redox couple, initial solution.
        @test system.components[system.solvent].name == "H2O"
        @test config.model isa Bdot
        @test config.logk_source == :polynomial
        @test config.redox_couple isa RedoxCouple
        @test config.solution.target_pH == 1.5
        @test config.solution.reagent_name == "H2SO4"

        state = initial_state(config)
        @test pH(state) ≈ 1.5 atol = 1e-9
        @test state.reagent_added > 0
        @test abs(charge_imbalance(state)) < 1e-10
        @test 0.1 < ionic_strength(state) < 0.5
        @test 0.6 < Eh(state, config.redox_couple) < 0.7
        @test saturation_index(state, "Gypsum") < 0 < saturation_index(state, "Jarosite(K)")
    end

    @testset "solution, redox and log K options" begin
        base = """
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, O2]
            temperature: 333.15
            """
        # Dissolved oxygen is a component: electron transfers are left out by default.
        config = load_text(base)
        @test "HS-" ∉ species_names(config.system.secondary)
        @test config.solution === nothing
        @test config.redox_couple === nothing
        @test_throws ArgumentError initial_state(config)
        # They come back by name, or all together with an empty reference list.
        @test "HS-" ∈ species_names(load_text(base * "redox_equilibrium: [HS-]\n").system.secondary)
        # At this temperature the polynomial of one species leaves its tabulated values: warned.
        everything = @test_logs (:warn, r"the database polynomial and the tabulated values differ") match_mode = :any load_text(base * "redox_reference: []\n")
        @test "H2" ∈ species_names(everything.system.secondary)

        # Totals must be neutral, unless a component balances the charge.
        totals = base * "solution:\n  totals: {H+: 0.2, SO4-2: 0.12, Fe+2: 0.03}\n"
        @test_throws ArgumentError load_text(totals)
        balanced = load_text(totals * "  charge_balance: SO4-2\n")
        @test balanced.solution.totals[3] ≈ 0.13
        state = initial_state(balanced)
        @test state.temperature == 333.15
        @test abs(charge_imbalance(state)) < 1e-10

        # Source of log K and interpolation of the activity parameters.
        table = load_text(totals * "  charge_balance: SO4-2\nlogk_source: table\n" *
                          "activity_interpolation: spline\n")
        @test table.logk_source == :table
        @test table.model.interpolation == :spline
        @test balanced.model.interpolation == :linear
        @test initial_state(table).logk_source == :table
        @test pH(initial_state(table)) != pH(state)

        # Other solvent name: it must be a component.
        @test_throws ArgumentError load_text("components: [H2O, H+]\nsolvent: D2O")
    end

    @testset "log K overrides" begin
        text = """
            components: [H2O, H+, SO4-2, Ca+2]
            solids: [{name: Gypsum}]
            logk_overrides:
              - species: Gypsum
                log_k: -4.50
                source: "anchored on Anhydrite Thermoddem + offset from a publication"
            """
        # A constant given without its reaction is read as that of the dissociation: warned.
        config = @test_logs (:warn, r"log K override of") match_mode = :any load_text(text)
        record = only(config.overrides)
        @test record.name == "Gypsum"
        @test record.source == "anchored on Anhydrite Thermoddem + offset from a publication"
        @test logk(only(config.system.logk_minerals), 298.15) ≈ -4.50 atol = 1e-12
        @test record.database_value ≈ -4.6046787 atol = 1e-6
        @test isempty(load_text("components: [H2O, H+]").overrides)
        # The source is mandatory; unknown species and unknown keys are refused.
        head = "components: [H2O, H+, SO4-2, Ca+2]\nsolids: [{name: Gypsum}]\nlogk_overrides:\n"
        @test_throws ArgumentError load_text(head * "  - {species: Gypsum, log_k: -4.5}\n")
        @test_logs (:warn, r"log K override of") match_mode = :any (@test_throws ArgumentError load_text(head * "  - {species: Gypsum, log_k: -4.5, source: ''}\n"))
        @test_logs (:warn, r"log K override of") match_mode = :any (@test_throws ArgumentError load_text(head * "  - {species: Calcite, log_k: -4.5, source: x}\n"))
        @test_throws ArgumentError load_text(head * "  - {species: Gypsum, log_k: -4.5, source: x, unit: y}\n")
        mineral = @test_logs (:warn, r"log K override of") match_mode = :any load_text(head * "  - {species: Gypsum, log_k: -4.5, source: x, kind: mineral}\n")
        @test mineral.overrides[1].kind == :mineral
        # Modes read from the file.
        two = "components: [H2O, H+, SO4-2, Ca+2]\nsolids: [{name: Gypsum}, {name: Anhydrite}]\nlogk_overrides:\n"
        relative = @test_logs (:warn, r"log K override of") match_mode = :any load_text(two * "  - {species: Gypsum, log_k: -4.5, source: x, relative_to: Anhydrite}\n")
        @test relative.overrides[1].mode == :relative_to
        @test relative.overrides[1].reference == "Anhydrite"
        value = @test_logs (:warn, r"log K override of") match_mode = :any load_text(two * "  - {species: Gypsum, log_k: -4.5, source: x, mode: value, delta_h: -1000.0}\n")
        @test value.overrides[1].mode == :value
        @test_throws ArgumentError load_text(two * "  - {species: Gypsum, log_k: -4.5, source: x, mode: other}\n")
        @test_throws ArgumentError load_text(two * "  - {species: Gypsum, log_k: -4.5, source: x, delta_h: 1.0}\n")
        @test_throws ArgumentError load_text(two * "  - {species: Gypsum, log_k: -4.5, source: x, mode: relative_to}\n")

        # Constants given for a reaction written explicitly: the constant applies to the
        # reaction as written, whatever its direction and its coefficients.
        written(reaction, value; extra = "") = load_text(two * "  - {species: Gypsum, reaction: \"$reaction\", log_k: $value, source: x$extra}\n")
        constant(config) = logk(config.system.logk_minerals[1], 298.15)
        @test constant(written("Gypsum = Ca+2 + SO4-2 + 2 H2O", -4.5)) ≈ -4.5
        @test constant(written("Ca+2 + SO4-2 + 2 H2O = Gypsum", 4.5)) ≈ -4.5
        @test constant(written("2 Gypsum = 2 Ca+2 + 2 SO4-2 + 4 H2O", -9.0)) ≈ -4.5
        # Through a secondary species of the system (CaSO4), combined with its constant.
        system = written("Gypsum = Ca+2 + SO4-2 + 2 H2O", -4.5).system
        pair = findfirst(s -> s.name == "CaSO4", system.secondary)
        @test constant(written("Gypsum = CaSO4 + 2 H2O", -2.3)) ≈ -2.3 + logk(system.logk_secondary[pair], 298.15)
        @test only(written("Gypsum = Ca+2 + SO4-2 + 2 H2O", -4.5; extra = ", relative_to: Anhydrite").overrides).mode == :relative_to
        heated = written("Ca+2 + SO4-2 + 2 H2O = Gypsum", 4.5; extra = ", mode: value, delta_h: 1000.0")
        # 1000 J/mol for the precipitation as written: -1000 J/mol for the dissolution.
        @test logk(heated.system.logk_minerals[1], 330.0) ≈ -4.5 - (-1000.0) / (8.31446261815324 * log(10)) * (1 / 330.0 - 1 / 298.15)
        @test heated.temperature == 298.15 && written("Gypsum = Ca+2 + SO4-2 + 2 H2O", -4.5; extra = ", temperature: 320.0").temperature == 298.15
        # A reaction that does not give the composition of the species is refused.
        @test_throws ArgumentError written("Gypsum + H+ = Ca+2 + SO4-2 + 2 H2O", -4.5)
        @test_throws ArgumentError written("Gypsum = Ca+2 + SO4-2", -4.5)
        @test_throws ArgumentError written("Anhydrite = Ca+2 + SO4-2", -4.5)
        @test_throws ArgumentError written("Gypsum = Ca+2 + SO4-2 + 2 H2O", -4.5; extra = ", delta_h: 1.0")
        # Without the reaction the constant is that of the stored dissociation, with a warning.
        @test_logs (:warn, r"without its reaction") match_mode = :any load_text(two * "  - {species: Gypsum, log_k: -4.5, source: x}\n")
    end

    @testset "warning on log K discrepancies" begin
        text = """
            components: [H2O, H+, SO4-2, Fe+2, Fe+3]
            temperature: 333.15
            solids: [{name: Copiapite}]
            """
        config = @test_logs (:warn, r"Copiapite") match_mode = :any load_text(text)
        found = logk_discrepancies(config.system, 333.15)
        @test first.(found) == ["Copiapite"]
        @test 0.05 < abs(last(only(found))) < 0.15
        @test isempty(logk_discrepancies(config.system, 298.15))
        @test length(logk_discrepancies(config.system, 333.15; threshold = 1e-3)) > 5
        # No warning at 25 degC, where the polynomial is exact.
        @test_logs load_text(replace(text, "333.15" => "298.15"))
    end

    @testset "defaults, custom solid and deferred sections" begin
        config = load_text("""
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, Co+2]
            exclude_species: [FeHSO4+]
            temperature: 315.15
            activity_model: davies
            solids:
              - name: Pyrite_Co
                formula: {Fe: 0.985, Co: 0.015, S: 2}
                initial: {mass_fraction: 0.675}
                dissolution: {law: electrochemical, order: 0.57}
            reactor:
              volume: 1.0
            solver: {method: Rodas5P, rtol: 1.0e-6}
            """)
        @test config.temperature == 315.15
        @test config.activity_model == :davies
        @test "FeHSO4+" ∉ species_names(config.system.secondary)
        @test isempty(config.system.minerals)

        solid = only(config.solids)
        @test solid.kind == :custom
        @test solid.formula == ["Co" => 0.015, "Fe" => 0.985, "S" => 2.0]
        @test solid.molar_mass ≈ 0.985 * 55.847 + 0.015 * 58.933 + 2 * 32.066 atol = 0.02
        @test solid.options["dissolution"]["order"] == 0.57
        @test solid.options["initial"]["mass_fraction"] == 0.675

        @test config.sections["reactor"]["volume"] == 1.0
        @test config.sections["solver"]["method"] == "Rodas5P"
        @test !haskey(config.sections, "biology")

        minimal = load_text("components: [H2O, H+]")
        @test minimal.temperature == 298.15
        @test minimal.activity_model == :bdot
        @test species_names(minimal.system.secondary) == ["OH-"]
    end

    @testset "invalid configurations" begin
        @test_throws ArgumentError load_config("does/not/exist.yaml")
        @test_throws ArgumentError load_text("temperature: 300.0")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nsolid: []")
        @test_throws ArgumentError load_text("components: H2O")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nactivity_model: pitzer")
        @test_throws ArgumentError load_text("components: [H2O, H+]\ndatabase: nope.xml")
        @test_throws ArgumentError load_text("components: [H2O, H+]\ntemperature: -5")
        @test_throws ArgumentError load_text("components: [H2O, Fe++]")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nsolids: [{name: Unknownite}]")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nsolids: [Gypsum]")
        @test_throws ArgumentError load_text(
            "components: [H2O, H+]\nsolids: [{name: X, formula: {Zz: 1}}]")
        @test_throws ArgumentError load_text(
            "components: [H2O, H+]\nsolids: [{name: Gypsum}]")   # Ca and SO4 missing
        @test_throws ArgumentError load_text("components: [H2O, H+]\nlogk_source: fit")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nactivity_interpolation: cubic")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nredox_couple: [Fe+3]")
        @test_throws ArgumentError load_text("components: [H2O, H+]\nsolution: {volume: 1}")
        @test_throws ArgumentError load_text(
            "components: [H2O, H+, SO4-2]\nsolution: {recipe: {H2SO4: 0.1}, pH: {target: 2}}")
    end

    @testset "a file that extends another" begin
        directory = mktempdir()
        mkdir(joinpath(directory, "variants"))
        write(joinpath(directory, "base.yaml"), """
            temperature: 315.15
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+, Ca+2]
            redox_couple: [Fe+3, Fe+2]
            solids:
              - name: Jarosite(K)
                precipitation: {law: nucleation, k: 2.0e-5, omega_crit: 1.0}
              - name: Gypsum
                precipitation: {law: fast_equilibrium, k: 1.0e-3}
            logk_overrides:
              - {species: Gypsum, reaction: "Gypsum = Ca+2 + SO4-2 + 2 H2O", log_k: -4.5, source: test}
              - {species: Jarosite(K), reaction: "Jarosite(K) + 6 H+ = K+ + 3 Fe+3 + 2 SO4-2 + 6 H2O", log_k: -11.0, source: test}
            solver: {method: Rodas5P, rtol: 1.0e-6}
            """)
        # Mappings are merged key by key, lists of named entries entry by entry; `null`
        # removes a key and `remove: true` an entry. The path is relative to the file.
        write(joinpath(directory, "variants", "variant.yaml"), """
            extends: ../base.yaml
            temperature: 328.15
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]
            redox_couple: null
            solids:
              - name: Jarosite(K)
                precipitation: {k: 5.0e-5}
              - {name: Gypsum, remove: true}
              - name: Goethite
                precipitation: {law: nucleation, k: 1.0e-3}
            logk_overrides:
              - {species: Gypsum, remove: true}
            solver: {rtol: 1.0e-7}
            """)
        base = load_config(joinpath(directory, "base.yaml"))
        variant = load_config(joinpath(directory, "variants", "variant.yaml"))
        @test variant.temperature == 328.15 && base.temperature == 315.15
        @test species_names(variant.system.components) == ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+"]
        @test variant.redox_couple === nothing && base.redox_couple !== nothing
        @test [s.name for s in variant.solids] == ["Jarosite(K)", "Goethite"]
        @test [s.name for s in base.solids] == ["Jarosite(K)", "Gypsum"]
        jarosite = variant.raw["solids"][1]["precipitation"]
        @test jarosite["k"] == 5.0e-5 && jarosite["law"] == "nucleation" && jarosite["omega_crit"] == 1.0
        @test [o["species"] for o in variant.raw["logk_overrides"]] == ["Jarosite(K)"]
        @test variant.raw["solver"] == Dict("method" => "Rodas5P", "rtol" => 1.0e-7)
        @test !haskey(variant.raw, "extends")
        # A second level, and the errors.
        write(joinpath(directory, "variants", "second.yaml"), "extends: variant.yaml\ntemperature: 300.0\n")
        second = load_config(joinpath(directory, "variants", "second.yaml"))
        @test second.temperature == 300.0 && [s.name for s in second.solids] == ["Jarosite(K)", "Goethite"]
        write(joinpath(directory, "missing.yaml"), "extends: nowhere.yaml\n")
        @test_throws ArgumentError load_config(joinpath(directory, "missing.yaml"))
        write(joinpath(directory, "absent.yaml"), "extends: base.yaml\nsolids: [{name: Quartz, remove: true}]\n")
        @test_throws ArgumentError load_config(joinpath(directory, "absent.yaml"))
        # A configuration rebuilt from its raw content is the same configuration.
        rebuilt = build_config(deepcopy(variant.raw), variant.path; database = variant.database)
        @test species_names(rebuilt.system.secondary) == species_names(variant.system.secondary)
        @test rebuilt.temperature == variant.temperature
    end
end
