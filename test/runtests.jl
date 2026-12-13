# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

using MultiphaseReactors
using Test
using TOML

# The database is loaded once and shared by all test files.
const DB = load_thermoddem()

# `verbose = true` prints the duration of every group: it is the record used to follow the
# cost of the suite on continuous integration.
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
    end
    @testset "io" begin
        include("io/test_config.jl")
        include("io/test_reactor_config.jl")
        # Written from configuration files: needs the helper of io/test_config.jl.
        include("speciation/test_ferric_sulfate.jl")
        include("reactor/test_pathways.jl")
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
