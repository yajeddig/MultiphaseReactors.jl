# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Outcome of the experimental multistep solver (`:fbdf`) at high ionic strength.
#
# Pyrite dissolution, ferrous iron oxidation and jarosite precipitation over 14 days in a
# sodium sulfate background: total iron from 8 to about 18 g/L, ionic strength from 1.4 to
# 1.6 mol/kg. This is beyond the domain of the B-dot model: a numerical case only, with
# arbitrary rate constants.
#
# The outcome of `:fbdf` on this case depends on the environment (versions of Julia and of
# the solver packages): it either completes or becomes unstable in the fast initial
# precipitation. It is therefore reported here and not asserted in the test suite.
#
#     julia --project=benchmark benchmark/solvers/fbdf_high_ionic_strength.jl

using MultiphaseReactors

const T = 315.15
const DURATION = 14 * 1440.0        # minutes: the unit of the rate constants

db = load_thermoddem()
system = ChemicalSystem(db, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"];
    minerals = ["Jarosite(K)"], solvent = "H2O")
model = activity_model(:bdot, db, system)
names = species_names(aqueous_species(system))
ferric, ferrous = findfirst(==("Fe+3"), names), findfirst(==("Fe+2"), names)

recipe = Dict("FeSO4" => 0.020, "Fe2(SO4)3" => 0.0616, "K2SO4" => 0.002, "Na2SO4" => 0.6)
initial = speciate(SpeciationProblem(system, model,
    solution_recipe(system; recipe, pH = 2.0, adjust_with = "H2SO4"); temperature = T))

solids = [
    formula_solid(system, "Pyrite", "FeS2"; amount = 1.0, molar_volume = 23.94e-6,
        surface = MonoSize(10e-6)),
    mineral_solid(system, "Jarosite(K)"),
]
nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
reactor = ReactorModel(system, model, initial; solids, reactions = [
    dissolution(system, solids, "Pyrite", ElectrochemicalRate(5e-6, ferric, ferrous; order = 0.57)),
    aqueous_reaction(system, "oxidation", Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0,
            "H2O" => 0.5), MassActionRate(1e-2, [ferrous => 1.0]); open = true),
    precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
])

println("Julia ", VERSION, ", initial ionic strength ",
    round(ionic_strength(initial); digits = 3), " mol/kg")
for solver in (:rodas5p, :fbdf)
    outcome = try
        simulation = simulate(reactor, (0.0, DURATION); solver, checks = :none)
        stats = simulation.solution.stats
        string("completed, ", stats.naccept, " steps accepted, ", stats.nreject,
            " rejected, element balance ", round(simulation.element_error; sigdigits = 2),
            ", charge balance ", round(simulation.charge_error; sigdigits = 2))
    catch err
        "failed: " * first(sprint(showerror, err), 80)
    end
    println(rpad(solver, 10), outcome)
end
