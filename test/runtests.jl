# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

using MultiphaseReactors
using Test
using TOML
using Logging

# Level of the suite, from the environment variable MR_TEST_LEVEL.
#
# - `fast` (default): everything but the test sets marked `@full_testset`, which are the
#   calibrations, the likelihood profiles, the sensitivity analyses and the complete run of
#   examples 3 to 6. Each of them is recorded as skipped, under its name.
# - `full`: the whole suite.
const LEVEL = lowercase(get(ENV, "MR_TEST_LEVEL", "fast"))
LEVEL in ("fast", "full") || error("MR_TEST_LEVEL is `fast` or `full`, not \"$LEVEL\"")
const FULL = LEVEL == "full"

# Tables that some tests print for the reader of the log (a comparison with a reference, a
# count of steps). They are written to `REPORT`: nowhere, unless MR_TEST_VERBOSE is true.
const REPORT = lowercase(get(ENV, "MR_TEST_VERBOSE", "false")) in ("true", "1", "yes") ? stdout : devnull

# Names of the test sets left to the full level.
const DEFERRED = String[]

"""
    @full_testset "name" begin ... end

A test set of the full level. In the fast level its body is not run: the test set holds
one skipped test, and its name goes to `DEFERRED`, listed at the end of the run.
"""
macro full_testset(name, body)
    run = Expr(:macrocall, Symbol("@testset"), __source__, name, body)
    skip = Expr(:macrocall, Symbol("@testset"), __source__, name, quote
        push!(DEFERRED, $name)
        @test_skip "left to the full level"
    end)
    # The whole expression is escaped: the names of the body are those of the test file.
    return esc(:(FULL ? $run : $skip))
end

println("Test level: ", LEVEL, FULL ? " (the whole suite)" :
                                      " (set MR_TEST_LEVEL=full for the whole suite)")

# The database is loaded once and shared by all test files.
const DB = load_thermoddem()

# `verbose = true` prints the duration of every group: it is the record used to follow the
# cost of the suite on continuous integration.
try
@testset verbose = true "MultiphaseReactors.jl" begin
    @testset "database" begin
        include("database/test_interpolation.jl")
        include("database/test_logk.jl")
        include("database/test_thermoddem.jl")
        include("database/test_selection.jl")
    end
    @testset "chemistry" begin
        include("chemistry/test_system.jl")
        include("chemistry/test_basis.jl")
        include("chemistry/test_override.jl")
    end
    @testset "activity" begin
        include("activity/test_models.jl")
    end
    @testset "speciation" begin
        include("speciation/test_native.jl")
        include("speciation/test_phreeqc.jl")
        include("speciation/test_pitzer.jl")
        include("speciation/test_initialization.jl")
        include("speciation/test_redox.jl")
    end
    @testset "reactor" begin
        include("reactor/test_surface.jl")
        include("reactor/test_reactor.jl")
        include("reactor/test_precipitation.jl")
        include("reactor/test_nucleation_growth.jl")
        include("reactor/test_solid_solution.jl")
        include("reactor/test_parameters.jl")
        include("reactor/test_biology.jl")
        include("reactor/test_solid_feed.jl")
        include("reactor/test_age_classes.jl")
    end
    @testset "io" begin
        include("io/test_config.jl")
        include("io/test_reactor_config.jl")
        include("io/test_solid_feed_config.jl")
        # Written from configuration files: needs the helper of io/test_config.jl.
        include("speciation/test_ferric_sulfate.jl")
        include("reactor/test_pathways.jl")
        include("reactor/test_workload.jl")
        include("io/test_reconciliation.jl")
    end
    @testset "observe" begin
        include("observe/test_operators.jl")
    end
    @testset "calibrate" begin
        include("calibrate/test_calibration.jl")
        include("calibrate/test_joint.jl")
    end
    @testset "examples" begin
        include("examples/test_examples.jl")
    end
end
finally
    if !isempty(DEFERRED)
        println("\n", length(DEFERRED), " test sets left to the full level (MR_TEST_LEVEL=full):")
        foreach(name -> println("  - ", name), DEFERRED)
    end
end
