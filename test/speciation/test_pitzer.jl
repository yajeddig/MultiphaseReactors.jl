# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Solubility of gypsum in sulfate solutions at 25 degC: the B-dot model of the package
# against PHREEQC with its Pitzer database. Not a pass/fail comparison: the two use
# different models and different constants. It measures how far the B-dot model drifts
# in concentrated sulfate solutions.

@testset "Gypsum solubility, B-dot against Pitzer" begin
    reference = TOML.parsefile(joinpath(@__DIR__, "..", "fixtures", "phreeqc", "pitzer_gypsum.toml"))
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Ca+2", "Na+"];
        minerals = ["Gypsum"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)

    # Calcium sulfate dissolved at saturation with gypsum, by bisection.
    function solubility(medium, molality)
        index(amount) = begin
            recipe = Dict("CaSO4" => amount)
            molality > 0 && (recipe[medium] = molality)
            state = speciate(SpeciationProblem(system, model, solution_recipe(system; recipe)))
            saturation_index(state, "Gypsum"), ionic_strength(state)
        end
        low, high = 1e-5, 0.5
        for _ in 1:60
            middle = sqrt(low * high)
            first(index(middle)) < 0 ? (low = middle) : (high = middle)
        end
        amount = sqrt(low * high)
        return amount, last(index(amount))
    end

    println(REPORT, "\nGypsum solubility at 25 degC (mol Ca per kg of water)")
    println(REPORT, rpad("medium", 8), rpad("mol/kg", 8), rpad("I (B-dot)", 11), rpad("Pitzer", 10),
        rpad("B-dot", 10), "deviation")
    deviations = Float64[]
    for point in reference["point"]
        amount, strength = solubility(point["medium"], point["molality"])
        deviation = amount / point["calcium"] - 1
        push!(deviations, deviation)
        println(REPORT, rpad(point["medium"], 8), rpad(point["molality"], 8), rpad(round(strength; digits = 2), 11),
            rpad(round(point["calcium"]; digits = 5), 10), rpad(round(amount; digits = 5), 10),
            round(100 * deviation; digits = 1), " %")
        @test isfinite(amount) && amount > 0
    end
    @test length(deviations) == 15
    # In pure water the two descriptions agree within a few percent.
    @test abs(deviations[1]) < 0.1
end
