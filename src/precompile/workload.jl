# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Work done once, when the package is precompiled: a small model is loaded, built and
# simulated, and the code compiled on the way is stored with the package. The first
# simulation of a session then runs without waiting for the compilation of the solver.
#
# This is possible because the type of what `simulate` gives to the solver does not depend
# on the model (see `build_callbacks`): what is compiled here serves every model that uses
# the same activity model and the same solver. The laws that the model below does not use
# are compiled at their first use, which takes a second or two.

using PrecompileTools: @compile_workload

# Load, build and simulate the small model of `workload.yaml`, with the saved times given
# as a range as well; returns the last simulation. An error is thrown as it is: the test
# suite calls this function (test/reactor/test_workload.jl), so that a failure of the
# workload fails the tests instead of going unnoticed.
function precompile_workload()
    Logging.with_logger(Logging.NullLogger()) do
        model = ReactorModel(load_config(joinpath(@__DIR__, "workload.yaml")))
        simulate(model, (0.0, 1.0))
        # Saved times given as a range, the usual way to ask for a table of results.
        simulate(model, (0.0, 1.0); saveat = range(0.0, 1.0; length = 3))
    end
end

@compile_workload begin
    # A failure here must not prevent the package from loading: it is reported, and the
    # compilation is then done at the first simulation, as without this file.
    try
        precompile_workload()
    catch error
        @warn "MultiphaseReactors: the precompilation workload failed; the first simulation will compile the solver" error
    end
end
