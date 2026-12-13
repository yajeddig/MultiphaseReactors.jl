# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# The experimental multistep solver (`:fbdf`) against the default solver (`:rodas5p`) on
# the coupled scenarios of the test suite: pyrite dissolution, ferrous iron oxidation and
# jarosite precipitation over 14 days, with and without events, with and without the
# exhaustion of the pyrite. Arbitrary rate constants.
#
# The outcome of `:fbdf` depends on the environment (processor, versions of Julia and of
# the solver packages): on the same scenario its element balance was 1e-10 on one machine
# and 2e-8 on another, above the criterion of the package (1e-8). It is therefore
# reported here and not asserted in the test suite.
#
#     julia --project=benchmark benchmark/solvers/fbdf_against_rodas5p.jl

using MultiphaseReactors
using Printf

const T = 315.15
const DURATION = 14 * 1440.0        # minutes: the unit of the rate constants

db = load_thermoddem()
system = ChemicalSystem(db, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"];
    minerals = ["Jarosite(K)"], solvent = "H2O")
model = activity_model(:bdot, db, system)
names = species_names(aqueous_species(system))
ferric, ferrous = findfirst(==("Fe+3"), names), findfirst(==("Fe+2"), names)
recipe = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02, "Na2SO4" => 0.01)
initial = speciate(SpeciationProblem(system, model,
    solution_recipe(system; recipe, pH = 1.8, adjust_with = "H2SO4"); temperature = T))
acid = formula_components(system, "H2SO4")
events = [Addition(5 * 1440.0, acid, 0.05; name = "acid"), Withdrawal(8 * 1440.0, 0.1; name = "sample")]

function reactor(; amount, k, oxidation, events = ReactorEvent[])
    solids = [formula_solid(system, "Pyrite", "FeS2"; amount, molar_volume = 23.94e-6,
            surface = MonoSize(10e-6)), mineral_solid(system, "Jarosite(K)")]
    nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
    return ReactorModel(system, model, initial; solids, events, reactions = [
        dissolution(system, solids, "Pyrite", ElectrochemicalRate(k, ferric, ferrous; order = 0.57)),
        aqueous_reaction(system, "oxidation", Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0,
                "H2O" => 0.5), MassActionRate(oxidation, [ferrous => 1.0]); open = true),
        precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
    ])
end

scenarios = [
    "no exhaustion" => reactor(; amount = 0.5, k = 1.5e-6, oxidation = 2e-3),
    "no exhaustion, events" => reactor(; amount = 0.5, k = 1.5e-6, oxidation = 2e-3, events),
    "exhaustion" => reactor(; amount = 0.001, k = 2e-4, oxidation = 1e-2),
    "exhaustion, events" => reactor(; amount = 0.001, k = 2e-4, oxidation = 1e-2, events),
]

println("Julia ", VERSION, ", ", Sys.CPU_NAME)
@printf("%-24s %-8s %7s %9s %12s %12s %14s\n", "Scenario", "Solver", "steps", "rejected",
    "elements", "charge", "pH difference")
for (label, model) in scenarios
    reference = simulate(model, (0.0, DURATION); checks = :none)
    for solver in (:rodas5p, :fbdf)
        try
            simulation = solver == :rodas5p ? reference :
                         simulate(model, (0.0, DURATION); solver, checks = :none)
            stats = simulation.solution.stats
            difference = pH(aqueous_state(simulation, DURATION)) - pH(aqueous_state(reference, DURATION))
            @printf("%-24s %-8s %7d %9d %12.1e %12.1e %14.1e\n", label, solver, stats.naccept,
                stats.nreject, simulation.element_error, simulation.charge_error, difference)
        catch err
            @printf("%-24s %-8s failed: %s\n", label, solver, first(sprint(showerror, err), 60))
        end
    end
end
