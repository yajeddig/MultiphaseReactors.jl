# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# The package simulates a small model while it is precompiled (src/precompile/workload.jl).
# A failure there only gives a warning, so that the package still loads: the tests would
# pass and only the first simulation would get slower. The function that the
# precompilation runs is called here, where an error fails the test.

@testset "precompilation workload" begin
    simulation = MultiphaseReactors.precompile_workload()
    @test simulation isa Simulation
    # The three saved times asked for, and no other: points fixed by the call, not by the
    # step control. An event in the interval would add its own.
    @test simulation.solution.t == [0.0, 0.5, 1.0]
    @test simulation.element_error < 1e-8
    @test simulation.charge_error < 1e-8

    # The model goes through the laws it announces: what is not there is compiled at the
    # first use instead.
    model = ReactorModel(load_config(joinpath(pkgdir(MultiphaseReactors), "src", "precompile", "workload.yaml")))
    laws = Set(nameof(typeof(reaction.law)) for reaction in model.reactions)
    for law in (:TransitionStateRate, :ElectrochemicalRate, :NucleationGrowthRate, :PrecipitationRate,
        :BioOxidationRate, :ProportionalControlRate)
        @test law in laws
    end
    @test !isempty(model.phases)                                   # a solid solution
    @test any(event -> event isa Controller, model.events)         # a pH controller
    @test model.equations.model isa Bdot                           # the default activity model
end
