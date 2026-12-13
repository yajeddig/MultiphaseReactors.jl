# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "log K override" begin
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Ca+2"];
        minerals = ["Gypsum", "FeSO4"], solvent = "H2O")
    source = "anchored on a database value + offset from a publication, Table 2"
    gypsum = system.logk_minerals[1]

    changed, record = override_logk(system, "Gypsum", -4.50; source)
    @test record.kind == :mineral
    @test record.value == -4.50
    @test record.database_value ≈ -4.6046787 atol = 1e-6
    @test record.source == source
    @test record.temperature == 298.15

    # The imposed value is met at the reference temperature, with both descriptions.
    @test logk(changed.logk_minerals[1], 298.15) ≈ -4.50 atol = 1e-12
    @test logk(changed.logk_minerals[1], 298.15; source = :table) ≈ -4.50 atol = 1e-9
    # The temperature dependence of the database is kept: constant shift.
    for T in (288.15, 315.15, 333.15), description in (:polynomial, :table)
        @test logk(changed.logk_minerals[1], T; source = description) -
              logk(gypsum, T; source = description) ≈ -4.50 - record.database_value atol = 1e-9
    end
    # Nothing else changes, and the original system is untouched.
    @test changed.logk_minerals[2] == system.logk_minerals[2]
    @test changed.logk_secondary == system.logk_secondary
    @test changed.nu_minerals == system.nu_minerals
    @test logk(system.logk_minerals[1], 298.15) ≈ record.database_value

    # Value given at another temperature.
    hot, _ = override_logk(system, "Gypsum", -4.80; source, temperature = 333.15)
    @test logk(hot.logk_minerals[1], 333.15) ≈ -4.80 atol = 1e-12

    # A secondary species, and a name shared by an aqueous species and a mineral.
    acid, record = override_logk(system, "HSO4-", -2.0; source)
    @test record.kind == :secondary
    @test logk(acid.logk_secondary[findfirst(==("HSO4-"), species_names(acid.secondary))], 298.15) ≈ -2.0
    @test_throws ArgumentError override_logk(system, "FeSO4", 1.0; source)
    _, record = override_logk(system, "FeSO4", 1.0; source, kind = :mineral)
    @test record.kind == :mineral

    # The saturation index follows.
    model = activity_model(:bdot, DB, system)
    totals = [0.0, 0.0, 0.02, 0.0, 0.02]
    before = speciate(SpeciationProblem(system, model, totals; water_mass = 1.0))
    after = speciate(SpeciationProblem(changed, model, totals; water_mass = 1.0))
    @test saturation_index(after, "Gypsum") - saturation_index(before, "Gypsum") ≈
          -(-4.50 - (-4.6046787640356)) atol = 1e-6

    # A source is mandatory.
    @test_throws ArgumentError override_logk(system, "Gypsum", -4.5; source = "  ")
    @test_throws UndefKeywordError override_logk(system, "Gypsum", -4.5)
    @test_throws ArgumentError override_logk(system, "Calcite", -4.5; source)
    @test_throws ArgumentError override_logk(system, "Gypsum", -4.5; source, kind = :solid)

    @testset "modes relative_to and value" begin
        jarosites = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+3", "K+", "Na+", "NH4+"];
            minerals = ["Jarosite(K)", "Jarosite(Na)", "Jarosite(NH4)", "Jarosite(H)"],
            solvent = "H2O")
        constant(sys, name) = sys.logk_minerals[findfirst(==(name), species_names(sys.minerals))]
        reference = constant(jarosites, "Jarosite(K)")
        anchor = "anchored on Jarosite(K) Thermoddem + offset from Gaboreau & Vieillard 2004, Table 2"
        temperatures = (298.15, 315.15, 328.15)

        # The shift mode keeps the enthalpy of each end member: the difference between
        # two end members drifts with temperature.
        shifted, record = override_logk(jarosites, "Jarosite(Na)", -7.05; source = anchor)
        @test record.mode == :shift
        drift = [logk(constant(shifted, "Jarosite(Na)"), T) - logk(reference, T) for T in temperatures]
        @test drift[1] ≈ 3.94 atol = 0.01
        @test drift[1] - drift[3] > 2.0

        # Relative to the K end member: the differences are constant at 25, 42 and 55 degC.
        entries = [
            (; name = "Jarosite(Na)", value = -7.05, source = anchor, relative_to = "Jarosite(K)"),
            (; name = "Jarosite(H)", value = -7.16, source = anchor, relative_to = "Jarosite(K)"),
            (; name = "Jarosite(NH4)", value = -8.25, source = anchor, relative_to = "Jarosite(K)"),
        ]
        anchored, records = apply_overrides(jarosites, entries)
        @test all(r -> r.mode == :relative_to && r.reference == "Jarosite(K)", records)
        @test records[1].database_value ≈ 6.738 atol = 1e-3           # raw value kept
        for (name, offset) in (("Jarosite(Na)", 3.94), ("Jarosite(H)", 3.83), ("Jarosite(NH4)", 2.74))
            for T in temperatures, description in (:polynomial, :table)
                difference = logk(constant(anchored, name), T; source = description) -
                             logk(reference, T; source = description)
                @test difference ≈ offset atol = 0.006
                @test difference ≈ logk(constant(anchored, name), 298.15) - logk(reference, 298.15) atol = 1e-9
            end
        end
        @test constant(anchored, "Jarosite(K)") == reference              # the anchor is untouched

        # A chain of references is resolved in order, whatever the order of the list.
        chain = [
            (; name = "Jarosite(H)", value = -7.0, source = anchor, relative_to = "Jarosite(Na)"),
            (; name = "Jarosite(Na)", value = -7.05, source = anchor, relative_to = "Jarosite(K)"),
        ]
        chained, _ = apply_overrides(jarosites, chain)
        @test logk(constant(chained, "Jarosite(H)"), 328.15) - logk(constant(chained, "Jarosite(Na)"), 328.15) ≈ 0.05 atol = 1e-9
        # Circular references are refused.
        circular = [
            (; name = "Jarosite(H)", value = -7.0, source = anchor, relative_to = "Jarosite(Na)"),
            (; name = "Jarosite(Na)", value = -7.05, source = anchor, relative_to = "Jarosite(H)"),
        ]
        @test_throws ArgumentError apply_overrides(jarosites, circular)
        @test_throws ArgumentError override_logk(jarosites, "Jarosite(Na)", -7.0; source = anchor,
            relative_to = "Jarosite(Na)")
        @test_throws ArgumentError override_logk(jarosites, "Jarosite(Na)", -7.0; source = anchor,
            relative_to = "HSO4-")                                        # not the same kind
        @test_throws ArgumentError apply_overrides(jarosites, [entries[1], entries[1]])

        # Value with an enthalpy of reaction: van 't Hoff equation.
        fixed, record = override_logk(jarosites, "Jarosite(Na)", -5.28; source = "wateq4f.dat",
            absolute = true, delta_h = -151_377.0)
        @test record.mode == :value
        curve = constant(fixed, "Jarosite(Na)")
        @test logk(curve, 298.15) ≈ -5.28 atol = 1e-12
        expected = -5.28 + 151_377.0 / (8.31446261815324 * log(10)) * (1 / 328.15 - 1 / 298.15)
        @test logk(curve, 328.15) ≈ expected atol = 1e-10
        # The tabulated description is a spline through the same curve on the database
        # grid (25 and 60 degC around this temperature): close, not identical.
        @test logk(curve, 328.15; source = :table) ≈ expected atol = 0.01
        # Without enthalpy: constant.
        flat, _ = override_logk(jarosites, "Jarosite(Na)", -5.28; source = "x", absolute = true)
        @test logk(constant(flat, "Jarosite(Na)"), 340.0) == -5.28
        @test_throws ArgumentError override_logk(jarosites, "Jarosite(Na)", -5.28; source = "x", delta_h = 1.0)
        @test_throws ArgumentError override_logk(jarosites, "Jarosite(Na)", -5.28; source = "x",
            absolute = true, relative_to = "Jarosite(K)")
    end
end
