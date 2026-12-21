# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

using ForwardDiff

@testset verbose = true "Parameters of the stoichiometry" begin
    T = 315.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"];
        minerals = ["Jarosite(K)"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    names = species_names(aqueous_species(system))
    index(name) = findfirst(==(name), names)
    initial = speciate(SpeciationProblem(system, model, solution_recipe(system;
            recipe = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02, "Na2SO4" => 0.01),
            pH = 1.8, adjust_with = "H2SO4"); temperature = T))
    acid = formula_components(system, "H2SO4")
    # Pyrite leaves part of its sulfur as elemental sulfur: 2 (1 - β) mol per mole, β
    # being the sulfate yield. Dated events: an addition of acid and a withdrawal.
    function reactor(coefficient)
        solids = [formula_solid(system, "Pyrite", "FeS2"; amount = 0.5, molar_volume = 23.94e-6,
                surface = MonoSize(10e-6)),
            mineral_solid(system, "Jarosite(K)"), mineral_solid(system, DB.minerals["S(alpha)"])]
        nu, ln_k = mineral_constants(system, "Jarosite(K)", T)
        reactions = [
            dissolution(system, solids, "Pyrite",
                ElectrochemicalRate(1.5e-6, index("Fe+3"), index("Fe+2"); order = 0.57);
                coproducts = ["S(alpha)" => coefficient]),
            aqueous_reaction(system, "oxidation", Dict("Fe+2" => -1.0, "H+" => -1.0,
                    "Fe+3" => 1.0, "H2O" => 0.5), MassActionRate(2e-3, [index("Fe+2") => 1.0]);
                open = true),
            precipitation(system, solids, "Jarosite(K)", PrecipitationRate(2e-5, nu, ln_k; ions = 6)),
        ]
        return ReactorModel(system, model, initial; solids, reactions,
            events = [Addition(2 * 1440.0, acid, 0.05; name = "acid"),
                Withdrawal(3 * 1440.0, 0.1; name = "sample")])
    end
    nominal = 0.72
    duration = 5 * 1440.0
    base = reactor(nominal)
    final(c; options...) = simulate(base, (0.0, duration); parameters = [c], options...).solution.u[end]

    @testset "the coefficient of a coproduct is a parameter" begin
        @test base.parameter_names == ["dissolution of Pyrite / S(alpha)"]
        @test base.parameters == [nominal]
        term = only(base.reactions[1].terms)
        @test term.parameter == 1 && term.nominal == nominal
        # One more mole of sulfur left in the solid: one less in solution, elements conserved.
        elements = element_matrix(system.components, system.elements)' * term.components
        @test elements ≈ -base.solids[3].elements atol = 1e-12
        @test term.solids == [3 => 1.0]
        @test isempty(base.reactions[2].terms) && isempty(base.reactions[3].terms)
        @test_throws ArgumentError simulate(base, (0.0, 1.0); parameters = [0.5, 0.5])
    end

    @testset "same result as a model rebuilt with the value" begin
        # The stoichiometry is not frozen at construction: another value is applied at
        # the simulation, and the balances still close.
        for value in (0.0, 0.4)
            simulation = simulate(base, (0.0, duration); parameters = [value])
            rebuilt = simulate(reactor(value), (0.0, duration))
            @test simulation.solution.u[end] ≈ rebuilt.solution.u[end] rtol = 1e-6
            @test simulation.element_error < 1e-8
            @test simulation.charge_error < 1e-8
        end
        default = simulate(base, (0.0, duration))
        @test default.solution.u[end] == final(nominal)
        sulfur, pyrite = solid_amount(default, "S(alpha)", duration), solid_amount(default, "Pyrite", duration)
        # 0.5 mol at the start, a tenth of the reactor withdrawn on day 3.
        @test 0 < sulfur < nominal * (0.5 - pyrite)
    end

    @testset "derivative of the final state: ForwardDiff against finite differences" begin
        automatic = ForwardDiff.derivative(final, nominal)
        step = 1e-3
        accurate(c) = final(c; reltol = 1e-10, abstol = 1e-13)
        differences = (accurate(nominal + step) .- accurate(nominal - step)) ./ 2step
        L = base.layout
        # Every part of the state depends on the coefficient.
        for range in (1:L.nc-1, L.solid_amount, L.extents, L.solutes)
            @test all(!=(0), differences[range])
        end
        scale = max.(abs.(differences), 1e-6 * maximum(abs, differences))
        deviation = maximum(abs.(automatic .- differences) ./ scale)
        println(REPORT, "\nDerivative of the final state with respect to the coefficient of S(alpha): ",
            "largest relative deviation between ForwardDiff and finite differences ",
            round(deviation; sigdigits = 2))
        @test deviation < 1e-3
        # More sulfur left as a solid: less sulfate and less acid in solution.
        sulfate = findfirst(==("SO4-2"), species_names(system.components))
        @test automatic[sulfate] < 0
        @test automatic[L.solid_amount[3]] > 0
    end

    @testset "what cannot be differentiated" begin
        controller = Controller(acid; threshold = 2.0, target = 1.8, rising = true, name = "pH")
        state = ForwardDiff.Dual{Nothing}.(base.initial, 1.0)
        @test_throws ArgumentError MultiphaseReactors.control_amount(state, base, controller)
    end
end
