# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Objectives of the stored calibrations of examples 3 to 6, recomputed at the stored values
# and printed with 13 significant digits, and whether the table of example 2 is the
# versioned one. It is the check to run before and after a change that must not move any
# result: the two outputs are then the same, line for line.
#
#     OPENBLAS_CORETYPE=HASWELL julia --project=. tools/regression/objectives.jl > before.txt
#     (the change)
#     OPENBLAS_CORETYPE=HASWELL julia --project=. tools/regression/objectives.jl > after.txt
#     diff before.txt after.txt
#
# The comparison only holds on one machine with one kernel of the linear algebra library:
# from one kernel of OpenBLAS to another the objectives differ in their sixth digit
# (examples/02_jarosite_solid_solution/README.md). `OPENBLAS_CORETYPE` fixes the kernel;
# any kernel that the processor supports will do, provided it is the same for both runs.
# The test suite compares the same objectives with their stored values at 1e-4 in relative,
# on any machine (full level).

using MultiphaseReactors
using Logging
using Printf
using TOML

const ROOT = pkgdir(MultiphaseReactors)
quiet(f) = with_logger(f, NullLogger())
report(example, name, stored, now) = @printf("example %d  %-28s stored %.6f  now %.13e\n", example, name, stored, now)

# Objective of a campaign at the values of a stored calibration.
function campaign_objective(directory, campaign, fit)
    problem = quiet(() -> load_campaign(joinpath(directory, "campaign_$campaign.yaml")))
    return quiet(() -> calibration_objective(problem, String.(fit["parameters"]) .=> Float64.(fit["values"])))
end
stored_fit(directory, name) = TOML.parsefile(joinpath(directory, "calibration", "fit_$name.toml"))

# The example scripts write their tables to a temporary directory, not over the versioned ones.
ENV["MULTIPHASEREACTORS_OUTPUT"] = mktempdir()
silently(f) = redirect_stdout(f, devnull)

# Example 2: the table of results.
module Two end
silently(() -> quiet(() -> Base.include(Two, joinpath(ROOT, "examples", "02_jarosite_solid_solution", "run.jl"))))
println("example 2  results.csv identical to the versioned table: ",
    read(joinpath(ENV["MULTIPHASEREACTORS_OUTPUT"], "results.csv")) ==
    read(joinpath(ROOT, "examples", "02_jarosite_solid_solution", "results.csv")))

# Example 3: the variants that the script of the example runs.
module Three end
silently(() -> quiet(() -> Base.include(Three, joinpath(ROOT, "examples", "03_hubau_abiotic_leaching", "run.jl"))))
for (variant, run) in sort!(collect(Base.invokelatest(getglobal, Three, :RUNS)); by = first)
    report(3, variant, run.fit["objective"], quiet(() -> calibration_objective(run.problem, run.values)))
end

# Examples 4 and 5: every campaign that has a stored calibration of its name. In example 5
# the test at 100 g/L is also predicted with the values calibrated at 50 g/L.
for (example, folder) in ((4, "04_hubau_bioleaching"), (5, "05_makinen_pulp_density"))
    directory = joinpath(ROOT, "examples", folder)
    campaigns = sort!([replace(file, r"^campaign_|\.yaml$" => "") for file in readdir(directory) if startswith(file, "campaign_")])
    for name in campaigns
        isfile(joinpath(directory, "calibration", "fit_$name.toml")) || continue
        fit = stored_fit(directory, name)
        report(example, name, fit["objective"], campaign_objective(directory, name, fit))
    end
end
let directory = joinpath(ROOT, "examples", "05_makinen_pulp_density"), fit = stored_fit(directory, "50")
    @printf("example 5  %-28s with the values of fit_50: now %.13e\n", "100", campaign_objective(directory, "100", fit))
end

# Example 6: the calibrations of its script, each on its own variant of the files.
module Six end
quiet(() -> Base.include(Six, joinpath(ROOT, "examples", "06_gypsum_nucleation_growth", "calibrate.jl")))
for name in sort!(collect(keys(Base.invokelatest(getglobal, Six, :FITS))))
    directory = joinpath(ROOT, "examples", "06_gypsum_nucleation_growth")
    isfile(joinpath(directory, "calibration", "fit_$name.toml")) || continue
    problem = quiet(() -> Base.invokelatest(Base.invokelatest(getglobal, Six, :problem_of), name))
    values = Base.invokelatest(Base.invokelatest(getglobal, Six, :fitted), name)
    report(6, name, stored_fit(directory, name)["objective"], quiet(() -> calibration_objective(problem, values)))
end
