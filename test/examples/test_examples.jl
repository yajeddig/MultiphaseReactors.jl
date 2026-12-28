# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# The example scripts are run inside the test process, each in its own module so that their
# top-level names do not collide. Running them here rather than in a separate process
# avoids loading and compiling the package a second time.

# The outputs of the examples go to a temporary directory: the suite rewrites no
# versioned file.
const EXAMPLE_OUTPUT = mktempdir()

function run_example(path)
    sandbox = Module(:Example)
    withenv("MULTIPHASEREACTORS_OUTPUT" => EXAMPLE_OUTPUT) do
        redirect_stdout(devnull) do
            Base.include(sandbox, path)
        end
    end
    return sandbox
end

# Value of a global of an example. The script defines it after the test set started:
# since Julia 1.12 such a binding is only visible through `invokelatest`.
result(sandbox::Module, name::Symbol) = Base.invokelatest(getglobal, sandbox, name)

@testset "Examples" begin
    examples = joinpath(pkgdir(MultiphaseReactors), "examples")
    @testset "01_fe_so4_speciation" begin
        directory = joinpath(examples, "01_fe_so4_speciation")
        before = read(joinpath(directory, "results.csv"), String)
        run_example(joinpath(directory, "run.jl"))
        after = read(joinpath(EXAMPLE_OUTPUT, "results.csv"), String)
        @test !isempty(after)
        # The committed results are those of the script.
        @test after == before
    end
    @testset "02_jarosite_solid_solution" begin
        directory = joinpath(examples, "02_jarosite_solid_solution")
        example = run_example(joinpath(directory, "run.jl"))
        # Criterion of the specification: final state within 1 % of the PHREEQC equilibrium.
        @test result(example, :WORST_DEVIATION) < 0.01
        @test result(example, :simulation).element_error < 1e-8
        @test only(e.time for e in result(example, :simulation).events if e.kind == :appearance) ≈ 277.7 atol = 0.5
        @test countlines(joinpath(EXAMPLE_OUTPUT, "results.csv")) > 100
    end
    # In both levels: every configuration and campaign file of examples 3 to 7 is read, and
    # one model of each example is simulated over a short time. What these examples compute
    # (stored calibrations, profiles, tables) is checked by the full level.
    @testset "examples 3 to 7: files read, short simulation" begin
        # Example, model simulated, short interval in its unit of time (days, days, days, s,
        # days). That of example 7 is the first hour of its start-up batch.
        short = [("03_hubau_abiotic_leaching", "config.yaml", (0.0, 0.05)),
            ("04_hubau_bioleaching", "config_55.yaml", (0.0, 0.05)),
            ("05_makinen_pulp_density", "config_50.yaml", (-0.04, 0.01)),
            ("06_gypsum_nucleation_growth", "config_50mM_21C.yaml", (0.0, 600.0)),
            ("07_makinen_minipilot", "config.yaml", (-52.916667, -52.87))]
        for (name, model, span) in short
            directory = joinpath(examples, name)
            files = filter(endswith(".yaml"), readdir(directory))
            configs = filter(!startswith("campaign"), files)
            @test model in configs
            # The warnings of these files are those of the examples themselves.
            Logging.with_logger(Logging.NullLogger()) do
                available = try
                    isdir(observations_path(load_config(joinpath(directory, model))))
                catch
                    false
                end
                # Every file of the directory is a campaign, loaded below, or a configuration.
                # A configuration is built as it stands. One with calibration parameters is
                # also built by its calibration problem, and the numbers that its linked
                # parameters set (several numbers for one parameter) are written in the
                # file with the values that these parameters give: the model of the file
                # alone is the starting point of its calibration. One without parameters
                # is a model, or a test of a campaign: a calibration of it alone is refused.
                number(raw, path) = (place = MultiphaseReactors.locate(raw, path); Float64(place[1][place[2]]))
                for file in configs
                    config = load_config(joinpath(directory, file))
                    @test ReactorModel(config) isa ReactorModel
                    parameters = get(get(config.sections, "calibration", Dict()), "parameters", [])
                    if isempty(parameters)
                        @test_throws ArgumentError CalibrationProblem(config, (0.0, 1.0))
                    elseif available
                        problem = CalibrationProblem(config, (0.0, 1.0))
                        @test ReactorModel(problem.config) isa ReactorModel
                        paths = unique!([string(target["path"]) for p in parameters for target in get(p, "targets", [])])
                        gaps = [abs(number(config.raw, path) - number(problem.config.raw, path)) for path in paths]
                        @test maximum(gaps; init = 0.0) < 1e-8
                    end
                end
                for file in setdiff(files, configs)
                    available || continue
                    @test !isempty(load_campaign(joinpath(directory, file)).trials)
                end
                simulation = simulate(load_config(joinpath(directory, model)), span)
                @test simulation.element_error < 1e-8
                @test last(simulation.solution.t) == span[2]
            end
        end
    end
    # Example 7 with age classes. Its trials are not simulated by the tests (up to forty
    # seconds each): their files are read and their models are built. What the classes
    # compute is checked against a quadrature in test/reactor/test_age_classes.jl.
    @testset "07_makinen_minipilot: files of the age classes" begin
        directory = joinpath(examples, "07_makinen_minipilot")
        Logging.with_logger(Logging.NullLogger()) do
            slurry(config) = only(f for f in config.raw["reactor"]["feeds"] if f["name"] == "slurry")
            for (file, parent) in (("config_age_classes.yaml", "config.yaml"), ("config_age_classes_1tau.yaml", "config_1tau.yaml"))
                config, reference = load_config(joinpath(directory, file)), load_config(joinpath(directory, parent))
                # The file differs from the one with one population by the classes of the pulp.
                @test all(key -> key == "reactor" || config.raw[key] == reference.raw[key], keys(reference.raw))
                @test config.raw["reactor"]["outflow"] == reference.raw["reactor"]["outflow"]
                @test all(key -> key == "cohorts" || slurry(config)[key] == slurry(reference)[key], keys(slurry(reference)))
                @test slurry(reference)["cohorts"] == Dict("count" => 1)
                model, single = ReactorModel(config), ReactorModel(reference)
                # Eight classes for the four sulfides, the carbonates in one population; the
                # window of the pyrite is five times that of the others.
                @test [(model.solids[ring.solid].name, length(ring.classes), ring.window) for ring in model.rings] ==
                      [("Pyrite", 8, 1.64583335), ("Sphalerite", 8, 0.32916667), ("Pyrrhotite", 8, 0.32916667), ("Pentlandites", 8, 0.32916667)]
                @test length(model.initial) == length(single.initial) + 4 * (3 * 8 + 1)
                @test model.parameter_names == single.parameter_names
                # The charge is in the solids themselves, and the classes start empty.
                amounts = model.initial[model.layout.solid_amount]
                @test amounts[1:length(single.solids)] == single.initial[single.layout.solid_amount]
                @test all(iszero, amounts[length(single.solids)+1:end])
            end
            available = try
                isdir(observations_path(load_config(joinpath(directory, "config.yaml"))))
            catch
                false
            end
            if available
                campaign = load_campaign(joinpath(directory, "campaign_age_classes.yaml"))
                reference = load_campaign(joinpath(directory, "campaign.yaml"))
                @test [t.name for t in campaign.trials] == ["steady", "steady_classes", "1tau", "1tau_classes"]
                description(c) = [(p.name, p.lower, p.upper, p.log, p.prior) for p in c.parameters]
                @test description(campaign) == description(reference)
                links(c, i) = [[(path, offset, factor) for (trial, path, offset, factor) in list if trial == i] for list in c.links]
                @test all(i -> links(campaign, i) == links(reference, 1), 1:4)
                # The trials with one population are those of campaign.yaml.
                for (name, i) in (("steady", 1), ("1tau", 3))
                    trial = only(t for t in reference.trials if t.name == name).problem
                    @test campaign.trials[i].problem.config.raw == trial.config.raw
                    @test campaign.trials[i].problem.tspan == trial.tspan && campaign.trials[i].problem.options == trial.options
                    # The trial with age classes has the span and the options of its trial
                    # with one population.
                    @test campaign.trials[i+1].problem.tspan == trial.tspan
                    @test campaign.trials[i+1].problem.options == trial.options
                end
            end
        end
    end
    @full_testset "03_hubau_abiotic_leaching" begin
        directory = joinpath(examples, "03_hubau_abiotic_leaching")
        # The measured data are not part of the package: the example is run only when
        # their directory is there.
        config = load_config(joinpath(directory, "config.yaml"))
        available = try
            isdir(observations_path(config))
        catch
            false
        end
        # Parameter sets of variant J on which the solver used to stop ("Unstable") right
        # after the start, with potassium, aluminium and silicon present as traces, and
        # one on which the consistency check after an event failed by a few percent.
        variant = load_config(joinpath(directory, "config_J.yaml"))
        paths = ["solids/Gangue/dissolution/rate", "reactions/oxidation by oxygen/law/k_ref",
            "solids/Pyrite/dissolution/k_ref", "solids/Pyrite/dissolution/coproducts/S(alpha)",
            "solids/Ore jarosite/precipitation/k"]
        # These sets take the rate law of pyrite outside the domain of its data: warned.
        @test_logs (:warn, r"the oxidised to reduced ratio went from") match_mode = :any begin
            for values in ([0.541, 0.57, 0.0168, 0.483, 3.13e-5], [2.85, 2.89, 0.0329, 0.656, 5.02e-5],
                [0.301, 1.34, 0.35, 0.571, 0.00883])
                simulation = simulate(with_values(variant, paths .=> values), (0.0, 24.0))
                @test simulation.element_error < 1e-8
            end
        end
        # A constant replaced in the configuration is designated by its species in a path.
        shifted = with_values(config, ["logk_overrides/Jarosite(H)/log_k" => -6.16])
        @test saturation_index(initial_state(shifted), "Jarosite(H)") ≈ saturation_index(initial_state(config), "Jarosite(H)") - 1 atol = 1e-8
        @test_throws ArgumentError with_values(config, ["logk_overrides/Quartz/log_k" => 1.0])
        # A failed integration tells where it stopped.
        failure = @test_logs (:warn, r"maxiters is needed") match_mode = :any try
            simulate(variant, (0.0, 24.0); maxiters = 20)
        catch error
            error
        end
        @test failure isa IntegrationFailure
        @test failure.retcode == :MaxIters && 0 < failure.time < 24
        @test length(failure.state) == length(ReactorModel(variant).initial)
        @test occursin("the integration stopped: MaxIters at t = ", sprint(showerror, failure))
        # Earlier variants, calibrated on this test alone: their stored calibrations
        # (calibration/fit_<variant>.toml). Root mean square deviations: acid in mmol,
        # cobalt yield in %, iron in mg/L, potential in mV.
        stored = Dict(name => TOML.parsefile(joinpath(directory, "calibration", "fit_$name.toml"))
                      for name in ("J", "G", "J_bio", "G_bio", "G_cu"))
        criterion(name) = stored[name]["aic"]
        after(name) = Dict(zip(stored[name]["series"], stored[name]["rms_after"]))
        @test after("G")["H"] < 60 && after("G")["Fe"] < 300
        @test after("G_bio")["Eh"] < 40 && after("G_bio")["Co"] < 12
        @test after("J_bio")["Eh"] < 60 && after("J_bio")["Co"] < 12
        # A supplementary oxidation of ferrous iron improves both schemes by far more
        # than its parameter costs.
        @test criterion("G_bio") < criterion("G") - 20
        @test criterion("J_bio") < criterion("J") - 20
        # The chemistry alone reproduces the cobalt but not the potential: the constant
        # of the pyrite ends on its lower bound.
        @test stored["G"]["at_bound"][findfirst(==("sulfide"), stored["G"]["parameters"])]
        @test after("G")["Co"] < 5 && after("G")["Eh"] > 40
        # With part of the hydrogen sulfide of the acid pathway exported, the elemental
        # sulfur measured is reproduced.
        @test after("G")["S0"] < 5 && after("G_bio")["S0"] < 10
        # Copper catalysis fits as well as the biological term by the information
        # criterion, but not the rise of the potential at the end of the test.
        @test abs(criterion("G_cu") - criterion("G_bio")) < 3
        @test after("G_cu")["Eh"] > 40 && after("G_bio")["Eh"] < 25
        # With the jarosite of the ore as the only sink, it is the iron that is given up.
        @test after("J")["Fe"] > 500
        @test criterion("G_bio") < criterion("J_bio")
        if available
            example = run_example(joinpath(directory, "run.jl"))
            runs = result(example, :RUNS)
            deviations = result(example, :DEVIATIONS)
            weekly = result(example, :WEEKLY)
            @test issetequal(keys(runs), ["free", "fixed", "copper"])
            @test result(example, :REFERENCE) == "copper"
            for (variant, run) in runs
                @test run.simulation.element_error < 1e-8
                @test run.simulation.charge_error < 1e-8
                @test all(>=(0), solid_amounts(run.simulation, result(example, :DURATION)))
                # The simulations with the calibrated values give back the deviations
                # and the objective stored.
                @test [deviations[variant][name] for name in run.fit["series"]] ≈
                      (haskey(run.fit, "rms") ? run.fit["rms"] : run.fit["rms_after"]) rtol = 1e-2
                @test calibration_objective(run.problem, run.values) ≈ run.fit["objective"] rtol = 1e-4
            end
            # The reference and the variant without copper have the biology of the tests
            # with nutrients (example 4, step A); the third has its activity calibrated.
            step_a = TOML.parsefile(joinpath(examples, "04_hubau_bioleaching", "calibration", "fit_55.toml"))
            biology = Dict(zip(step_a["parameters"], step_a["values"]))
            for variant in ("fixed", "copper")
                @test runs[variant].problem.config.raw["biology"]["mu_max"] == biology["activity"]
                @test runs[variant].problem.config.raw["biology"]["Ks"] == biology["half_saturation"]
                @test !("biology" in first.(runs[variant].values))
            end
            @test Dict(runs["free"].values)["biology"] > 10 * biology["activity"]
            # The reference has the lowest information criterion and holds the iron...
            @test runs["copper"].fit["aic"] < runs["fixed"].fit["aic"] < runs["free"].fit["aic"]
            @test deviations["copper"]["Fe"] < 40 && deviations["fixed"]["Fe"] < 40 && deviations["free"]["Fe"] > 80
            # ... but not the potential of the last two weeks: its documented defect. The
            # free activity holds the potential and misses the iron.
            @test weekly["copper"]["Eh"][3] < -40 && weekly["copper"]["Eh"][4] < -40
            @test weekly["fixed"]["Eh"][3] < -60 && weekly["fixed"]["Eh"][4] < -60
            @test all(r -> abs(r) < 30, weekly["free"]["Eh"])
            @test deviations["free"]["Eh"] < 25 && deviations["copper"]["Eh"] > 40
            @test countlines(joinpath(EXAMPLE_OUTPUT, "results.csv")) == 3 * 121 + 1
        else
            @info "Example 3 skipped: measured data not found"
            @test_skip available
        end
    end

    @full_testset "04_hubau_bioleaching" begin
        directory = joinpath(examples, "04_hubau_bioleaching")
        available = try
            isdir(observations_path(load_config(joinpath(directory, "config_N55.yaml"))))
        catch
            false
        end
        if available
            example = run_example(joinpath(directory, "run.jl"))
            campaign, fit = result(example, :CAMPAIGN), result(example, :FIT)
            @test [trial.name for trial in campaign.trials] == ["original", "autoclaved", "N55", "N55_fig3"]
            # The growth rate is shared; the activity is per gene copy or per cell; the
            # initial biomass is free without inoculum and has a prior with the inoculum.
            names = [p.name for p in campaign.parameters]
            @test all(name -> name in names, ["growth_rate", "activity", "activity_cell", "biomass[original]",
                "biomass[autoclaved]", "biomass_N55", "ferric_iron[N55_fig3]"])
            @test !("yield" in names)
            @test only(p.prior for p in campaign.parameters if p.name == "biomass_N55") == (8.4e9, 0.5)
            @test first.(MultiphaseReactors.observation_groups(campaign)) ==
                  ["Eh", "H", "Co", "Fe", "copies", "H_fig3", "Co_fig3", "Fe_fig3", "cells"]
            for simulation in result(example, :SIMULATIONS)
                @test simulation.element_error < 1e-8
                @test simulation.charge_error < 1e-8
            end
            # The stored calibration goes with the versioned configurations.
            @test fit !== nothing && fit["parameters"] == [p.name for p in campaign.parameters if p.calibrate]
            @test result(example, :OBJECTIVE) ≈ fit["objective"] rtol = 1e-4
            # Gene copies at day 14 within twice their uncertainty (0.3 in log10), a
            # biomass at day 7 more than ten times smaller without inoculum than with
            # it, and cells of the test of Fig. 3 that start from their count and grow.
            rows = result(example, :RESULTS)
            biomass(trial, day) = only(row.biomass for row in rows[trial] if row.t == day)
            @test abs(log10(biomass("original", 14.0) / 2.0e7)) < 0.6
            @test abs(log10(biomass("autoclaved", 14.0) / 3.0e7)) < 0.6
            @test abs(log10(biomass("N55", 14.0) / 3.4e7)) < 0.6
            @test biomass("autoclaved", 7.0) < 0.1 * biomass("N55", 7.0)
            @test biomass("N55_fig3", 0.0) ≈ 4.66e8 rtol = 1e-3
            @test 2 < biomass("N55_fig3", 14.0) / biomass("N55_fig3", 0.0) < 30
            @test countlines(joinpath(EXAMPLE_OUTPUT, "results_55.csv")) == 2 * 97 + 85 + 57 + 1
            # Step 4: the tests at 42 and 48 degC. The parameters shared by the tests at
            # 55 degC are written in the configuration with the values calibrated at step A.
            campaign_T, fit_T = result(example, :CAMPAIGN_T), result(example, :FIT_T)
            @test [trial.name for trial in campaign_T.trials] == ["KCC", "TW48"]
            @test [trial.problem.config.temperature for trial in campaign_T.trials] == [315.15, 321.15]
            calibrated_A = Dict(zip(fit["parameters"], fit["values"]))
            raw = first(campaign_T.trials).problem.config.raw
            solid(name) = only(s for s in raw["solids"] if s["name"] == name)
            @test solid("Gangue")["dissolution"]["k_ref"] == calibrated_A["gangue"]
            @test solid("Pyrite")["dissolution"]["k_ref"] == calibrated_A["sulfide"]
            @test solid("Goethite")["precipitation"]["k"] == calibrated_A["goethite"]
            # Cobalt of the altered sulfides in mg per kg of ore (0.21374 kg, 58.9332 g/mol).
            @test solid("FeS-alt")["formula"]["Co"] * solid("FeS-alt")["initial"]["amount"] * 58.9332e3 / 0.21374 ≈
                  calibrated_A["cobalt_altered"] rtol = 1e-4
            # Activation energies: those of the pyrite and of the gangue are fixed, that of
            # the growth of the jarosite is calibrated with its prior, those of the sink of
            # ferric iron and of the acid pathway are fixed at 0, and every rate has its
            # reference at 55 degC.
            @test solid("Pyrite")["dissolution"]["Ea"] == 83000.0
            @test solid("Gangue")["dissolution"]["Ea"] == 22000.0
            @test solid("Goethite")["precipitation"]["Ea"] == 0.0
            @test only(d for d in solid("FeS-alt")["dissolution"] if d["name"] == "acid")["Ea"] == 0.0
            @test all(s -> s["T_ref"] == 328.15, (solid("Gangue")["dissolution"], solid("Pyrite")["dissolution"],
                solid("Goethite")["precipitation"], solid("Ore jarosite")["precipitation"], solid("New jarosite")["precipitation"]))
            parameter_T(name) = only(p for p in campaign_T.parameters if p.name == name)
            @test !any(p -> p.name in ("gangue_energy", "sink_energy", "acid_energy"), campaign_T.parameters)
            @test (parameter_T("jarosite_energy").lower, parameter_T("jarosite_energy").upper) == (0.0, 1.5e5)
            @test parameter_T("jarosite_energy").prior == (8.7e4, 2.0e4)
            # Biology proper to each test: half-saturation within a decade of that of step A,
            # decay between 0 and 0.2 per day.
            for test in ("KCC", "TW48")
                @test (parameter_T("decay[$test]").lower, parameter_T("decay[$test]").upper) == (0.0, 0.2)
                @test parameter_T("half_saturation[$test]").lower ≈ calibrated_A["half_saturation"] / 10 rtol = 0.01
                @test parameter_T("half_saturation[$test]").upper ≈ calibrated_A["half_saturation"] * 10 rtol = 0.01
            end
            @test first.(MultiphaseReactors.observation_groups(campaign_T)) == ["Eh", "H", "Co", "Fe", "K_removed", "S0_oxidised", "cells"]
            # The acid of the test at 42 degC starts at 0.47 mol/kg; the potassium removed and
            # the elemental sulfur oxidised are observed once, with their given uncertainties.
            observation(trial, name) = only(o for o in trial.problem.observations if o.name == name)
            @test observation(campaign_T.trials[1], "H").operator.offset == 0.47
            for trial in campaign_T.trials
                @test observation(trial, "K_removed").operator.offset == 100.0
                @test (observation(trial, "K_removed").series.times, observation(trial, "K_removed").sigma) == ([14.0], [5.0])
                @test (observation(trial, "S0_oxidised").series.times, observation(trial, "S0_oxidised").sigma) == ([14.0], [11.0])
            end
            simulations_T = result(example, :SIMULATIONS_T)
            for simulation in simulations_T
                @test simulation.element_error < 1e-8
                @test simulation.charge_error < 1e-8
            end
            @test fit_T !== nothing && fit_T["parameters"] == [p.name for p in campaign_T.parameters if p.calibrate]
            @test result(example, :OBJECTIVE_T) ≈ fit_T["objective"] rtol = 1e-4
            # The potassium removed and the elemental sulfur oxidised are within 1.5 times
            # their given uncertainties of the measurements.
            for (trial, simulation) in zip(campaign_T.trials, simulations_T), (name, sigma) in (("K_removed", 5.0), ("S0_oxidised", 11.0))
                measured = observation(trial, name)
                @test abs(observe(measured.operator, simulation, 14.0) - only(measured.series.values)) < 1.5 * sigma
            end
            # The cells start from their count, and the potential is that of the Nernst
            # equation: the correlation of Yue et al. is written beside it.
            rows_T = result(example, :RESULTS_T)
            @test first(rows_T["KCC"]).biomass ≈ 5.07e8 rtol = 1e-3
            @test first(rows_T["TW48"]).biomass ≈ 4.84e8 rtol = 1e-3
            @test all(row -> row.Eh != row.Eh_yue, rows_T["KCC"])
            @test countlines(joinpath(EXAMPLE_OUTPUT, "results_T.csv")) == 2 * 57 + 1
            # History and sensitivities, stored with the parameters of their campaigns: the
            # two other activation energies calibrated between 0 and 100 kJ/mol (and, with
            # them, each test alone, the acid curve of the test at 42 degC read from 0, the
            # activation energy of the gangue at 0 and at 40 kJ/mol); the sink at 100 kJ/mol;
            # no prior on the activation energy of the jarosite.
            other_campaign(name) = load_campaign(joinpath(directory, "campaign_$name.yaml"))
            stored_T(name) = TOML.parsefile(joinpath(directory, "calibration", "fit_$name.toml"))
            for name in ("T_free", "T_KCC", "T_TW48", "T_origin", "T_gangue0", "T_gangue40", "T_sink100", "T_noprior", "T_sink100_noprior")
                @test stored_T(name)["parameters"] == [p.name for p in other_campaign(name).parameters if p.calibrate]
            end
            for name in ("sink_energy", "acid_energy")
                free = only(p for p in other_campaign("T_free").parameters if p.name == name)
                @test (free.lower, free.upper) == (0.0, 1.0e5)
            end
            @test observation(other_campaign("T_origin").trials[1], "H").operator.offset == 0.0
            energy(trial, name, law) = only(s for s in trial.problem.config.raw["solids"] if s["name"] == name)[law]["Ea"]
            for (name, value) in (("gangue0", 0.0), ("gangue40", 40000.0)), trial in other_campaign("T_$name").trials
                @test energy(trial, "Gangue", "dissolution") == value
            end
            for name in ("T_sink100", "T_sink100_noprior"), trial in other_campaign(name).trials
                @test energy(trial, "Goethite", "precipitation") == 100000.0
            end
            for name in ("T_noprior", "T_sink100_noprior")
                @test only(p for p in other_campaign(name).parameters if p.name == "jarosite_energy").prior === nothing
            end
            # Likelihood profile of the activation energy of the jarosite, computed with the
            # two other energies calibrated.
            profile_T = TOML.parsefile(joinpath(directory, "calibration", "profile_T_free_jarosite_energy.toml"))
            @test profile_T["parameter"] == "jarosite_energy" && extrema(profile_T["values"]) == (3.0e4, 1.5e5)
            @test minimum(profile_T["objective"]) ≈ stored_T("T_free")["objective"] atol = 0.5
            # Sensitivity of step A: the elemental sulfur oxidised of the test of Fig. 3 as
            # an observation; the stored calibration of step A is not replaced.
            sensitivity_A = other_campaign("55S0")
            @test stored_T("55S0")["parameters"] == fit["parameters"] == [p.name for p in sensitivity_A.parameters if p.calibrate]
            @test (observation(sensitivity_A.trials[4], "S0_oxidised").series.values, observation(sensitivity_A.trials[4], "S0_oxidised").sigma) == ([45.6], [11.0])
            # The configuration of step 4 brought back to 55 degC, with the values of the
            # test of Fig. 3 at step A, gives the simulation of step A for that test.
            single = load_campaign(joinpath(directory, "campaign_T_KCC.yaml"))
            assignments = MultiphaseReactors.trial_assignments(single, vcat(
                ["jarosite_energy" => 8.7e4, "sink_energy" => 0.0, "acid_energy" => 0.0, "decay[KCC]" => 0.0],
                ["$name[KCC]" => calibrated_A[name] for name in ("growth_rate", "half_saturation", "activity_cell", "sulfur_rate_cell")],
                ["$name[KCC]" => calibrated_A["$name[N55_fig3]"] for name in ("soluble_cobalt", "soluble_iron", "ferric_iron")]))[1]
            push!(assignments, "temperature" => 328.15, "reactions/oxidation by oxygen/law/k_ref" => 1.62,
                "biology/biomass/initial" => 8.9643e11)
            at_55 = @test_logs (:warn, r"the oxidised to reduced ratio went from") match_mode = :any simulate(
                with_values(only(single.trials).problem.config, assignments), (0.0, 14.0); reltol = 1.0e-4, maxiters = 3000)
            step_A = result(example, :SIMULATIONS)[4]
            for name in ("Gangue", "Pyrite", "Goethite", "FeS-alt", "Biomass", "S(alpha)")
                @test solid_amount(at_55, name, 14.0) ≈ solid_amount(step_A, name, 14.0) rtol = 1e-6
            end
            # Step B: the test in acidified water with the biology of step A.
            decisive = run_example(joinpath(directory, "decisive.jl"))
            stored_fit(form, biology) = TOML.parsefile(joinpath(directory, "calibration", "fit_B_$(form)_$biology.toml"))
            step_a = Dict(zip(fit["parameters"], fit["values"]))
            for form in ("exponential", "constant", "linear"), biology in ("free", "fixed", "copper")
                problem = Base.invokelatest(result(decisive, :problem), form, biology)
                calibrated = [p.name for p in problem.parameters if p.calibrate]
                # The half-saturation is that of step A; so is the activity per copy,
                # unless it is free, and it is then not calibrated.
                @test problem.config.raw["biology"]["Ks"] == step_a["half_saturation"]
                @test ("biology" in calibrated) == (biology == "free")
                biology == "free" || @test problem.config.raw["biology"]["mu_max"] == step_a["activity"]
                @test ("copper" in calibrated) == (biology == "copper")
                # The stored calibrations go with the stored step A.
                entry = stored_fit(form, biology)
                @test entry["parameters"] == calibrated
                @test entry["half_saturation"] == step_a["half_saturation"]
                biology == "free" || @test entry["activity_per_copy"] == step_a["activity"]
            end
            for form in ("exponential", "constant", "linear")
                # The activity of step A cannot do better than the free one.
                @test stored_fit(form, "free")["objective"] < stored_fit(form, "fixed")["objective"] + 0.5
            end
            entry = stored_fit("exponential", "fixed")
            problem = Base.invokelatest(result(decisive, :problem), "exponential", "fixed")
            @test calibration_objective(problem, entry["parameters"] .=> Float64.(entry["values"])) ≈ entry["objective"] rtol = 1e-4
            copper = only(p for p in Base.invokelatest(result(decisive, :problem), "linear", "copper").parameters if p.name == "copper")
            @test copper.prior == (656.64, 1.0)
            # Balances written into the stored calibrations: the cobalt of the ore is
            # shared between the solution and its carriers.
            entry = stored_fit("exponential", "copper")
            @test entry["cobalt_soluble_at_the_start_percent"] + sum(entry["cobalt_share_percent"]) ≈ 100 rtol = 1e-6
            @test issetequal(keys(entry["saturation_index"]), ["Schwertmannite", "Jarosite(K)", "Goethite"])
            @test all(<(-5), entry["saturation_index"]["Schwertmannite"])
            # Last tests, on the exponential biomass with copper.
            base = Dict{String,Float64}(zip(entry["parameters"], Float64.(entry["values"])))
            variant(name) = Base.invokelatest(result(decisive, :problem), "exponential", "copper", name)
            calibrated(problem) = [p.name for p in problem.parameters if p.calibrate]
            for name in ("sink", "sink_free", "sulfur", "sink_sulfur")
                file = joinpath(directory, "calibration", "fit_B_exponential_copper_$name.toml")
                @test TOML.parsefile(file)["parameters"] == calibrated(variant(name))
            end
            # The sink limited by a solubility replaces the growth of the goethite; its
            # constant has the prior of Thermoddem, or none.
            sink = variant("sink")
            @test "schwertmannite" in calibrated(sink) && !("goethite" in calibrated(sink))
            @test only(p.prior for p in sink.parameters if p.name == "schwertmannite_constant") == (8.98235, 2.0)
            @test only(p.prior for p in variant("sink_free").parameters if p.name == "schwertmannite_constant") === nothing
            # Without sulfur reducing ferric iron, the variant is the base when the sulfur
            # of the base all leaves as hydrogen sulfide.
            sulfur = variant("sulfur")
            @test "sulfur_ferric" in calibrated(sulfur) && !("sulfur_acid" in calibrated(sulfur))
            @test base["sulfur_acid"] == 0
            values = [name => get(base, name, 0.0) for name in calibrated(sulfur)]
            @test calibration_objective(sulfur, values) ≈ entry["objective"] rtol = 1e-4
            # With all of it reducing ferric iron, the reduced pool ends as elemental sulfur.
            reduced = simulate(sulfur, [name => (name == "sulfur_ferric" ? 1.0 : value) for (name, value) in values])
            @test reduced.element_error < 1e-8 && reduced.charge_error < 1e-8
            @test solid_amount(reduced, "H2S exported", 24.0) == 0
            @test solid_amount(reduced, "S(alpha)", 24.0) > solid_amount(reduced, "FeS-alt", 0.0)
        else
            @info "Example 4 skipped: measured data not found"
            @test_skip available
        end
    end

    @full_testset "05_makinen_pulp_density" begin
        directory = joinpath(examples, "05_makinen_pulp_density")
        available = try
            isdir(observations_path(load_config(joinpath(directory, "config_50.yaml"))))
        catch
            false
        end
        if available
            example = run_example(joinpath(directory, "run.jl"))
            campaigns, fit = result(example, :CAMPAIGNS), result(example, :FIT)
            calibrated, predicted = campaigns["50"], campaigns["100"]
            # The test at 100 g/L has the parameters of the test at 50 g/L and twice its
            # solids; nothing else differs.
            description(campaign) = [(p.name, p.lower, p.upper, p.log, p.prior) for p in campaign.parameters]
            @test description(predicted) == description(calibrated)
            @test length(calibrated.parameters) == 9
            raw(campaign) = only(campaign.trials).problem.config.raw
            amounts(campaign) = Dict(s["name"] => s["initial"]["amount"] for s in raw(campaign)["solids"] if haskey(s, "initial"))
            for (name, amount) in amounts(calibrated)
                @test amounts(predicted)[name] ≈ 2 * amount rtol = 1e-5 atol = 1e-12
            end
            for key in ("solution", "biology", "reactor", "temperature", "components")
                @test raw(predicted)[key] == raw(calibrated)[key]
            end
            @test only(calibrated.trials).problem.config.temperature == 303.15
            # pH held between two bounds by an acid and a base, each on its side.
            feeds = Dict(f["name"] => f for f in raw(calibrated)["reactor"]["feeds"])
            @test all(name -> feeds[name]["trigger"]["type"] == "proportional" && feeds[name]["trigger"]["range"] == [1.5, 2.0], ("acid", "base"))
            @test (feeds["acid"]["reagent"], feeds["base"]["reagent"]) == ("H2SO4", "NaOH")
            # The stored calibration goes with the versioned configuration.
            @test fit !== nothing && fit["parameters"] == [p.name for p in calibrated.parameters if p.calibrate]
            @test result(example, :OBJECTIVE) ≈ fit["objective"] rtol = 1e-4
            values = result(example, :VALUES)
            simulations = result(example, :SIMULATIONS)
            for name in ("50", "100")
                @test simulations[name].element_error < 1e-8 && simulations[name].charge_error < 1e-8
                # The sodium is absent until the base is added: released then, none lost.
                @test any(e -> e.kind == :release && e.name == "Na+" && e.time > 1.0, simulations[name].events)
            end
            # The iron starts oxidised, at +885 mV, an hour before the first measurement.
            config = only(calibrated.trials).problem.config
            @test only(calibrated.trials).problem.tspan == (-0.04, 14.0)
            @test 1000 * Eh(aqueous_state(simulations["50"], -0.04), config.redox_couple) ≈ 885.0 atol = 1.0
            @test all(t -> 1.45 < pH(aqueous_state(simulations["50"], t)) < 2.15, 0.0:1.0:14.0)
            # Whatever the shares calibrated, the minerals hold all the cobalt of the tailings
            # (9.92653 mmol) and the nickel that is not refractory (3.18607 mmol in all).
            share = Dict(values)
            assigned = with_values(config, MultiphaseReactors.trial_assignments(calibrated, values)[1]).raw
            held(element) = sum(s["formula"][element] * s["initial"]["amount"] for s in assigned["solids"]
                                if haskey(s, "formula") && haskey(s["formula"], element))
            @test held("Co") ≈ 9.92653e-3 rtol = 1e-4
            @test held("Ni") ≈ (1 - share["nickel_refractory"]) * 3.18607e-3 rtol = 1e-4
            pentlandites = only(s for s in assigned["solids"] if s["name"] == "Pentlandites")
            @test sum(pentlandites["formula"][metal] for metal in ("Co", "Ni", "Fe")) ≈ 9 rtol = 1e-6
            @test 0 <= share["cobalt_pentlandite"] <= 0.40
            # Calibration at 50 g/L within the limits of the criterion; the prediction at
            # 100 g/L is outside them (README.md): the model gives the same yields at both
            # pulp densities.
            criterion = result(example, :CRITERION)
            @test length(criterion) == 5
            cobalt, nickel, potential, iron, base = criterion
            @test cobalt[4] < 3 && nickel[4] < 3 && potential[4] < 25 && iron[4] < 5
            @test cobalt[2] > cobalt[3] && iron[2] > iron[3]
            rows = result(example, :RESULTS)
            @test abs(last(rows["50"]).Co - last(rows["100"]).Co) < 25
            @test countlines(joinpath(EXAMPLE_OUTPUT, "results.csv")) == 142 + 202 + 1
            # Sensitivities: the base acts below pH 1.3; sulfate yield of the pyrite of 0.64,
            # calibrated again. Profiles of four parameters.
            other(name) = load_campaign(joinpath(directory, "campaign_$name.yaml"))
            for load in ("50", "100")
                low = Dict(f["name"] => f["trigger"]["range"] for f in only(other("$(load)_pH13").trials).problem.config.raw["reactor"]["feeds"])
                @test low["acid"] == low["base"] == [1.3, 2.0]
                pyrite = only(s for s in only(other("$(load)_yield064").trials).problem.config.raw["solids"] if s["name"] == "Pyrite")
                @test pyrite["dissolution"]["coproducts"] == Dict("S(alpha)" => 0.72)
            end
            stored = TOML.parsefile(joinpath(directory, "calibration", "fit_50_yield064.toml"))
            @test stored["parameters"] == fit["parameters"]
            for name in ("pyrite", "cobalt_pentlandite", "activity_cell", "jarosite")
                profile = TOML.parsefile(joinpath(directory, "calibration", "profile_50_$name.toml"))
                @test profile["parameter"] == name
                # A point whose calibration failed is stored as a string.
                @test minimum(filter(x -> x isa Real, profile["objective"])) ≈ fit["objective"] atol = 0.5
            end
            # Delay of six hours before the first measurement: the same campaigns, started earlier.
            for load in ("50", "100")
                delayed, reference = only(other("$(load)_delay6h").trials).problem, only(campaigns[load].trials).problem
                @test delayed.tspan == (-0.25, reference.tspan[2])
                @test delayed.config.raw == reference.config.raw
            end
            # Joint calibration of the two pulp densities: the same 9 parameters, shared, the
            # growth rate allowed down to 0.01 per day. The second campaign only differs by
            # its starting values, built by hand where the oxidation capacity limits.
            joint, capacity = other("joint"), other("joint_capacity")
            for campaign in (joint, capacity)
                @test [t.name for t in campaign.trials] == ["50", "100"]
                @test [t.problem.tspan for t in campaign.trials] == [only(c.trials).problem.tspan for c in (calibrated, predicted)]
                @test [p.name for p in campaign.parameters] == [p.name for p in calibrated.parameters]
                for (p, q) in zip(campaign.parameters, calibrated.parameters)
                    @test (p.upper, p.log, p.prior) == (q.upper, q.log, q.prior)
                    @test p.lower == (p.name == "growth_rate" ? 0.01 : q.lower)
                end
            end
            start = Dict(p.name => p.value for p in capacity.parameters)
            @test start["half_saturation"] == 1.0e-4 && start["growth_rate"] == 0.07
            @test start["pyrite"] ≈ 5 * Dict(values)["pyrite"] rtol = 0.01
            # At least eight starts in the two families; the best of them is the stored
            # result of the family around the start built by hand.
            families = [TOML.parsefile(joinpath(directory, "calibration", "fit_$name.toml")) for name in ("joint", "joint_capacity")]
            @test all(family -> family["parameters"] == fit["parameters"], families)
            objectives = [o for family in families for o in family["objective_of_each_start"] if o isa Real]
            @test length(objectives) >= 8
            best = families[2]
            @test best["objective"] ≈ minimum(objectives) rtol = 1e-6
            stored_values(entry) = [name => Float64(value) for (name, value) in zip(entry["parameters"], entry["values"])]
            @test calibration_objective(capacity, stored_values(best)) ≈ best["objective"] rtol = 1e-4
            # The five starts of that family end at the same point.
            @test all(==("converged"), best["status_of_each_start"])
            @test maximum(best["objective_of_each_start"]) - best["objective"] < 0.2
            # Where the oxidation capacity limits, the element balances close far below the
            # tolerance of the check (the equations written in cells are weighted).
            for simulation in simulate(capacity, stored_values(best))
                @test simulation.element_error < 1e-12
            end
            # The calibrated regime is the opposite of that of the calibration at 50 g/L:
            # slow growth, half-saturation far below the ferrous iron.
            found = Dict(zip(best["parameters"], best["values"]))
            @test found["growth_rate"] < 0.2 && found["half_saturation"] < 1.0e-4 && found["activity_cell"] > 10 * Dict(values)["activity_cell"]
            # Calibration at 100 g/L alone: that test only, with the parameters and the bounds
            # of the joint campaigns; the second campaign has the starting values built by hand.
            alone, alone_capacity = other("100alone"), other("100alone_capacity")
            for campaign in (alone, alone_capacity)
                @test only(campaign.trials).name == "100"
                @test only(campaign.trials).problem.tspan == only(predicted.trials).problem.tspan
                # The same configuration file; its numbers take the values of the parameters
                # of each campaign.
                @test only(campaign.trials).problem.config.path == only(predicted.trials).problem.config.path
                @test description(campaign) == description(joint)
            end
            @test Dict(p.name => p.value for p in alone_capacity.parameters) == start
            # Eight starts in the two families; the best is in the family around the
            # calibration at 50 g/L. Both end in the regime of the surface, the
            # half-saturation near its upper bound: the regime is not identified.
            families = [TOML.parsefile(joinpath(directory, "calibration", "fit_$name.toml")) for name in ("100alone", "100alone_capacity")]
            objectives = [o for family in families for o in family["objective_of_each_start"] if o isa Real]
            @test length(objectives) == 8
            best = families[1]
            @test best["objective"] ≈ minimum(objectives) rtol = 1e-6
            @test calibration_objective(alone, stored_values(best)) ≈ best["objective"] rtol = 1e-4
            @test all(family -> Dict(zip(family["parameters"], family["values"]))["half_saturation"] > 5.0e-3, families)
            @test abs(families[2]["objective"] - best["objective"]) < 0.5
            # With these values the test at 50 g/L, predicted, is far from its calibration.
            @test calibration_objective(calibrated, stored_values(best)) > 5 * fit["objective"]
        else
            @info "Example 5 skipped: measured data not found"
            @test_skip available
        end
    end

    @full_testset "06_gypsum_nucleation_growth" begin
        directory = joinpath(examples, "06_gypsum_nucleation_growth")
        available = try
            isdir(observations_path(load_config(joinpath(directory, "config_50mM_21C.yaml"))))
        catch
            false
        end
        if available
            example = run_example(joinpath(directory, "run.jl"))
            indices, campaign = result(example, :INDICES), result(example, :CAMPAIGN)
            table(file) = [split(line, ',') for line in readlines(file)[2:end]]
            # The committed tables are those of the script.
            for (file, rows) in (("saturation_indices.csv", 8), ("temperature_dependence.csv", 5))
                stored, written = table(joinpath(directory, file)), table(joinpath(EXAMPLE_OUTPUT, file))
                @test length(stored) == length(written) == rows
                @test all(isapprox(parse(Float64, a), parse(Float64, b); atol = 2e-4)
                          for (old, new) in zip(stored, written) for (a, b) in zip(old, new))
            end
            # Equimolar mixture of CaCl2 and Na2SO4 in 80 g of water: Na+ and Cl- at twice
            # the concentration of the calcium and of the sulfate.
            @test [(row.concentration, row.temperature) for row in indices] ==
                  [(50, 4), (50, 12), (50, 21), (50, 30), (50, 40), (75, 21), (100, 21), (150, 21)]
            for (row, trial) in zip(indices, campaign.trials)
                config = trial.problem.config
                @test trial.name == "$(row.concentration)mM_$(row.temperature)C"
                @test config.temperature ≈ 273.15 + row.temperature
                state = initial_state(config)
                total(name) = state.totals[findfirst(==(name), species_names(config.system.components))]
                amount = row.concentration / 1000 * 0.08
                @test total("Ca+2") ≈ amount && total("SO4-2") ≈ amount
                @test total("Na+") ≈ 2 * amount && total("Cl-") ≈ 2 * amount
                @test only(ReactorModel(config).reactions).law isa NucleationGrowthRate
            end
            # Saturation indices: with the Davies equation the package is close to the
            # authors at 21 degC; the B-dot model of the configurations is below. In
            # temperature the index of the package falls less than that of the authors.
            for row in indices
                row.temperature == 21 && @test abs(row.davies - row.authors) < 0.03
                @test 0 < row.davies - row.bdot < 0.14
                @test 0.5 < row.precipitable < 0.8
                @test row.temperature == 21 ? row.ionic_strength < 6 * row.concentration / 1000 : true
            end
            cold, warm = indices[1], indices[5]
            @test 0.05 < cold.bdot - warm.bdot < 0.07 && cold.authors - warm.authors ≈ 0.13
            # PHREEQC with the database of the authors gives their indices; with its Pitzer
            # database it is the B-dot model of the package that it is closest to.
            for row in indices
                @test abs(row.minteq - row.authors) < 0.006
                @test 0.005 < row.minteq_molar - row.minteq < 0.025
                @test abs(row.bdot - row.pitzer) < 0.025
                row.concentration > 50 && @test row.davies - row.pitzer > 0.05
            end
            # From 4 to 40 degC the index of the authors falls twice as much as that of the
            # package, the Pitzer reference in between. The three constants of minteq.v4
            # put in the package account for the whole gap.
            falls, steps = result(example, :FALL), result(example, :TEMPERATURE)
            @test falls.minteq ≈ 0.129 atol = 2e-3
            @test falls.bdot < falls.pitzer < falls.minteq
            @test falls.pitzer ≈ 0.098 atol = 2e-3
            @test falls.swapped ≈ [0.062, 0.083, 0.119, 0.130] atol = 2e-3
            @test all(row -> abs(row.swapped[end] - row.minteq) < 0.01, steps)
            # Gypsum is most soluble near 20 degC in Thermoddem and in pitzer.dat; minteq.v4
            # has a constant enthalpy.
            @test argmax([row.gypsum for row in steps]) == argmax([row.gypsum_pitzer for row in steps]) == 3
            @test issorted([row.gypsum_minteq for row in steps])
            @test all(row -> abs(row.gypsum - row.gypsum_pitzer) < 0.025, steps)
            @test result(example, :NUCLEATION_RATIO) ≈ [45, 4.7e6] rtol = 0.03
            # Observations: the induction time of the reflection (020) of the table, in
            # log10, with the uncertainty that the metadata of the data describe (spread
            # between the reflections with a floor of 0.05, and 15 s on the zero of time).
            rows = table(joinpath(observations_path(first(campaign.trials).problem.config), "tables_S3_S6_pure_system.csv"))
            @test length(rows) == 23
            for (row, trial) in zip(indices, campaign.trials)
                observation = only(trial.problem.observations)
                times = Dict(r[4] => parse(Float64, r[5]) for r in rows
                             if (parse(Int, r[1]), parse(Int, r[2])) == (row.concentration, row.temperature))
                @test parse(Float64, only(r[3] for r in rows if r[1] == string(row.concentration) && r[2] == string(row.temperature) && r[4] == "020")) == row.authors
                @test observation.operator == Log10Of(InductionTime("Gypsum"; threshold = 0.02))
                @test only(observation.series.values) ≈ log10(times["020"])
                logs = log10.(values(times))
                spread = sqrt(sum(abs2, logs .- sum(logs) / length(logs)) / (length(logs) - 1))
                @test only(observation.sigma) ≈ hypot(max(spread, 0.05), 15 / (times["020"] * log(10))) atol = 6e-4
            end
            @test only(values(MultiphaseReactors.observation_groups(campaign) |> Dict)) == 1:8
            # The chain runs from the files to the residuals; the constants of the files are
            # placeholders, and nothing is expected of their values.
            @test [p.name for p in campaign.parameters if p.calibrate] == ["A_n", "B_n", "Ea_n"]
            @test [p.name for p in campaign.parameters if !p.calibrate] == ["k_g", "Ea_g", "order", "threshold"]
            start = reduce(vcat, MultiphaseReactors.series_residuals(campaign, Pair{String,Float64}[]))
            @test length(start) == 8 && all(isfinite, start)
            # Induction times alone do not separate the nucleation from the growth: the
            # same times with eight times more nuclei that grow half as fast.
            traded = reduce(vcat, MultiphaseReactors.series_residuals(campaign, ["A_n" => 8 * 8.6e10, "k_g" => 0.5e-4]))
            @test maximum(abs, traded .- start) < 0.1
            # A growth too slow for the threshold to be reached is still observed, later.
            slow = reduce(vcat, MultiphaseReactors.series_residuals(campaign, ["k_g" => 1.0e-6]))
            @test all(isfinite, slow) && all(slow .> start .+ 3)

            # Calibrations on the eight curves. The stored values give the stored objectives,
            # and the committed curves are those of the script.
            problems, objectives = result(example, :PROBLEMS), result(example, :OBJECTIVES)
            fit(name) = TOML.parsefile(joinpath(directory, "calibration", "fit_$name.toml"))
            for name in result(example, :CURVES)
                @test objectives[name] ≈ fit(name)["objective"] rtol = 1e-4
                @test fit(name)["points"] == 249 && length(fit(name)["groups"]) == 8
            end
            curves, written = table(joinpath(directory, "results.csv")), table(joinpath(EXAMPLE_OUTPUT, "results.csv"))
            @test length(curves) == length(written) == 4 * 8 * 201
            @test all(isapprox(parse(Float64, a[4]), parse(Float64, b[4]); atol = 5e-3) for (a, b) in zip(curves, written))
            # Each curve is observed up to its last point, where the model is one. The
            # main calibration holds the growth fixed.
            main = problems["curves"]
            @test [length(only(t.problem.observations).series.values) for t in main.trials] == [26, 46, 22, 49, 21, 27, 28, 30]
            @test [t.problem.tspan[2] for t in main.trials] == 60 .* [300, 240, 200, 125, 60, 10, 10, 10]
            @test all(t -> only(t.problem.observations).operator.normalisation == t.problem.tspan[2], main.trials)
            @test [p.name for p in main.parameters if p.calibrate] == ["A_n", "B_n", "Ea_n"]
            @test [p.name for p in main.parameters if !p.calibrate] == ["k_g", "Ea_g", "order"]
            @test fit("curves")["fixed"] == Dict("k_g" => 1.0e-4, "Ea_g" => 0.0, "order" => 2.0)
            @test fit("curves_order_1")["fixed"]["order"] == 1
            # The curves do not separate the nucleation from the growth: the same residuals
            # with eight times more nuclei that grow half as fast, and with the activation
            # energy moved from the nucleation to the growth.
            calibrated = Dict{String,Float64}(zip(fit("curves")["parameters"], fit("curves")["values"]))
            at(pairs...) = reduce(vcat, MultiphaseReactors.series_residuals(main, vcat(collect(calibrated), collect(pairs))))
            reference = at()
            @test maximum(abs, at("A_n" => 8 * calibrated["A_n"], "k_g" => 0.5e-4) .- reference) < 0.1
            @test maximum(abs, at("Ea_n" => calibrated["Ea_n"] - 6.0e4, "Ea_g" => 2.0e4) .- reference) < 0.1
            # With the growth constant of the files, the mass of the nuclei is a negligible
            # share of the gypsum; in the free calibration it reaches a tenth of it at
            # 150 mmol/L, and without growth it is all of it.
            nuclei = result(example, :NUCLEI)
            @test maximum(nuclei["curves"]) < 1e-9 && maximum(nuclei["curves_order_1"]) < 1e-9
            @test 0.05 < nuclei["curves_order_1_free"][8] < 0.2
            @test minimum(nuclei["curves_no_growth"]) > 0.99
            # Likelihood profiles. Main calibration, and the same at order 1: the three
            # parameters are bounded on both sides. Free calibration (order 1): the profile
            # of the growth constant is flat over five decades and falls towards its lower
            # bound, where the solid is made of its nuclei; the curves do not bound it from
            # below.
            profiles = result(example, :PROFILES)
            for name in ("curves", "curves_order_1"), parameter in ("A_n", "B_n", "Ea_n")
                @test profiles[(name, parameter)]["bounded"] == [true, true]
                @test length(profiles[(name, parameter)]["values"]) == 14
            end
            @test profiles[("curves", "B_n")]["interval"] ≈ [17.62, 18.95] atol = 0.01
            @test profiles[("curves_order_1", "B_n")]["interval"] ≈ [24.98, 26.21] atol = 0.01
            flat = profiles[("curves_order_1_free", "k_g")]
            plateau = [objective for (value, objective) in zip(flat["values"], flat["objective"]) if 1.0e-6 < value < 1.0e-2]
            @test length(plateau) >= 6 && maximum(plateau) - minimum(plateau) < 5
            @test flat["bounded"] == [false, true] && argmin(flat["objective"]) == 1
            @test profiles[("curves_order_1_free", "Ea_n")]["bounded"][1] == false
            # Order of the growth: the fit improves as it rises, and the calibrated order is
            # far above the order of 2 that is fixed beforehand.
            objective(name) = fit(name)["objective"]
            @test objective("curves_order_free") < objective("curves_order_3") < objective("curves") <
                  objective("curves_no_growth") < objective("curves_order_1_free") < objective("curves_order_1")
            @test 3.5 < fit("curves_order_free")["values"][4] < 5.5
            # The law of nucleation and growth gives the induction times of the article,
            # which it was not calibrated on: within about 1 standard deviation at order 2,
            # within 2.2 at order 1.
            deviations(name) = fit(name)["induction_times"]["residuals"]
            @test maximum(abs, deviations("curves")) <= 1.05 && maximum(abs, deviations("curves_order_1")) < 2.2
            # The empirical law with a constant delay follows the curves at 50 mmol/L and
            # fails at 100 and 150 mmol/L, where its delay is longer than the measurement;
            # it does not give the induction times.
            empirical = fit("empirical")
            @test empirical["parameters"] == ["k", "Ea", "order", "t_induction", "induction_width"]
            @test [(p.name, p.value) for p in problems["empirical"].parameters if !p.calibrate] ==
                  [("B_induction", 0.0), ("Ea_induction", 0.0)]
            @test empirical["rms"][7] > 0.2 && empirical["rms"][8] > 0.3 && empirical["values"][4] > 600
            @test maximum(abs, deviations("empirical")) > 8
            # One uncertainty per curve hides a curve that is missed: with one uncertainty
            # for all, at the same values, the constant delay is the last of the
            # calibrations, behind the law of nucleation and growth of order 1.
            common = result(example, :COMMON_OBJECTIVES)
            @test objective("empirical") < objective("curves") && common["empirical"] > common["curves"] + 250
            @test argmax(common) == "empirical" && argmin(common) == "empirical_classical"
            @test common["curves"] < common["curves_order_1"] - 150
            # Empirical law with a delay of the classical form, against the criterion
            # written beforehand: it follows the curves at 100 and 150 mmol/L; at
            # 50 mmol/L it is within 0.02 of the constant delay except at 40 degC, by 0.001;
            # its induction times at 2 % are far too short.
            classical, criterion = fit("empirical_classical"), result(example, :CRITERION)
            @test classical["parameters"][6:7] == ["B_induction", "Ea_induction"]
            @test (criterion.concentrated, criterion.dilute, criterion.induction) == (true, false, false)
            @test all(classical["rms"][1:4] .<= empirical["rms"][1:4] .+ 0.02)
            @test 0.02 < classical["rms"][5] - empirical["rms"][5] < 0.025
            @test objective("empirical_classical") < objective("curves_order_free")
            @test minimum(deviations("empirical_classical")) < -10
            @test 7 < classical["values"][6] < 9
            # Calibrated again with one uncertainty for all: the same order.
            again(name) = fit(name * "_common")["objective"]
            @test again("empirical_classical") < again("curves") < again("empirical")
            @test length(fit("curves_common")["groups"]) == 1
            # Mixing taken 15 s earlier or later for the three curves of 10 min: the barrier
            # moves by more than its interval, the sum of the activation energies does not.
            early, late = fit("curves_early"), fit("curves_late")
            @test early["values"][2] ≈ 16.44 atol = 0.05
            @test late["values"][2] ≈ 20.49 atol = 0.05
            @test abs(early["Ea_n_plus_3_Ea_g"] - fit("curves")["Ea_n_plus_3_Ea_g"]) < 5
            @test fit("curves_order_1_early")["values"][2] ≈ 22.96 atol = 0.05
            @test fit("curves_order_1_late")["values"][2] ≈ 26.41 atol = 0.05
            # With the Davies equation the barrier hardly moves.
            @test fit("curves_davies")["values"][2] ≈ fit("curves")["values"][2] atol = 0.3
            # Calibration on the induction times alone: the same product A_n k_g^3 whatever
            # the growth constant, the same sum of activation energies however it is shared,
            # and a barrier that the threshold does not move.
            induction = result(example, :INDUCTION_FITS)
            @test induction["order"] == ["base", "threshold_1", "threshold_5", "order_1", "growth_x10", "growth_energy_40", "davies"]
            @test induction["base"]["objective"] < 3 && induction["order_1"]["objective"] < 2
            @test induction["growth_x10"]["log10_A_n_k_g3"] ≈ induction["base"]["log10_A_n_k_g3"] atol = 0.01
            @test induction["growth_x10"]["values"][1] ≈ induction["base"]["values"][1] / 1000 rtol = 0.02
            @test induction["growth_energy_40"]["Ea_n_plus_3_Ea_g"] ≈ induction["base"]["Ea_n_plus_3_Ea_g"] atol = 0.2
            @test all(name -> isapprox(induction[name]["values"][2], induction["base"]["values"][2]; atol = 0.1), ("threshold_1", "threshold_5"))
            # The barrier is the same on the induction times and on the curves, at each order.
            @test induction["base"]["values"][2] ≈ fit("curves")["values"][2] atol = 0.5
            @test induction["order_1"]["values"][2] ≈ 22.56 atol = 0.05
        end
    end

    @full_testset "07_makinen_minipilot" begin
        directory = joinpath(examples, "07_makinen_minipilot")
        available = try
            isdir(observations_path(load_config(joinpath(directory, "config.yaml"))))
        catch
            false
        end
        if available
            example = run_example(joinpath(directory, "run.jl"))
            campaign = result(example, :CAMPAIGN)
            call(name, arguments...) = Base.invokelatest(result(example, name), arguments...)
            # The model and the parameters are those of example 5, without any change: same
            # parameters with the same targets, values of the stored calibrations, and the
            # solids, the biology and the temperature of the test at 100 g/L.
            five = joinpath(examples, "05_makinen_pulp_density")
            reference = load_campaign(joinpath(five, "campaign_joint_capacity.yaml"))
            description(c) = [(p.name, p.lower, p.upper, p.log, p.prior) for p in c.parameters]
            @test description(campaign) == description(reference)
            @test [[(path, offset, factor) for (trial, path, offset, factor) in list if trial == 1] for list in campaign.links] ==
                  [[(path, offset, factor) for (trial, path, offset, factor) in list if trial == 2] for list in reference.links]
            values = result(example, :VALUES)
            @test sort(collect(keys(values))) == ["100alone", "50", "joint_capacity"]
            for (name, pairs) in values
                stored = TOML.parsefile(joinpath(five, "calibration", "fit_$name.toml"))
                @test first.(pairs) == stored["parameters"] && last.(pairs) == stored["values"]
            end
            raw(trial) = trial.problem.config.raw
            batch = raw(only(t for t in reference.trials if t.name == "100"))
            @test [t.name for t in campaign.trials] == ["steady", "1tau", "2tau", "5tau", "160h"]
            for trial in campaign.trials, key in ("solids", "biology", "temperature", "components")
                @test raw(trial)[key] == batch[key]
            end
            # What the trials change: the feed before day 0, and the end of the continuous phase.
            slurry(trial) = only(f for f in raw(trial)["reactor"]["feeds"] if f["name"] == "slurry")["trigger"]
            τ = 79 / 24
            @test [slurry(t)["from"] for t in campaign.trials] ≈ [-10τ, -τ, -2τ, -5τ, -10τ] atol = 1e-5
            @test [slurry(t)["until"] for t in campaign.trials] ≈ [7, 7, 7, 7, 160 / 24] atol = 1e-6
            @test all(t -> slurry(t)["residence_time"] ≈ τ, campaign.trials)
            @test all(t -> t.problem.tspan[1] ≈ slurry(t)["from"] - 20 && t.problem.tspan[2] == 14.0, campaign.trials)
            @test all(t -> raw(t)["reactor"]["outflow"] == Dict("follows" => "slurry"), campaign.trials)
            simulations = result(example, :SIMULATIONS)
            @test length(simulations) == 15
            @test all(s -> s.element_error < 1e-8 && s.charge_error < 1e-8, Base.values(simulations))
            # Start of the start-up batch: the iron oxidised up to +875 mV, at pH 1.6.
            start = aqueous_state(simulations[("joint_capacity", "steady")], campaign.trials[1].problem.tspan[1])
            @test 1000 * Eh(start, campaign.trials[1].problem.config.redox_couple) ≈ 875.0 atol = 1.0
            @test pH(start) ≈ 1.6 atol = 1e-6
            # Verdicts (README.md). The main set fails in every trial: its biomass grows
            # more slowly than it is withdrawn and is washed out, and nothing is leached.
            verdicts = result(example, :VERDICTS)
            trials = ["steady", "1tau", "2tau", "5tau", "160h"]
            @test all(name -> verdicts[("joint_capacity", name)] == "failed", trials)
            @test all(name -> verdicts[("100alone", name)] == "failed", trials)
            @test all(name -> verdicts[("50", name)] == "compatible with the experimental uncertainty", trials)
            main = result(example, :CRITERION)[("joint_capacity", "steady")]
            @test length(main) == 9 && !any(line -> line.deviation <= line.limit, main)
            @test all(line -> line.simulated < 1, main[1:3])
            cells(name, t) = solid_amount(simulations[("joint_capacity", name)], "Biomass", t)
            dilution, growth = 1 / τ, Dict(values["joint_capacity"])["growth_rate"]
            @test growth < dilution / 3
            # Between the start of the feed and day 0 the growth is at its saturation.
            @test cells("steady", 0.0) / cells("steady", -10τ) ≈ exp(-(dilution - growth) * 10τ) rtol = 0.05
            @test cells("1tau", 0.0) > 100 * cells("steady", 0.0)
            # The two other sets keep their biomass: the ferrous iron of the plateau is the
            # one at which the cells grow at the dilution rate.
            for name in ("50", "100alone")
                state = call(:state, name, "steady", 7.0)
                @test state.ferrous ≈ call(:steady_ferrous, name) rtol = 0.02
                @test call(:growth_rate, name, "steady", 7.0) ≈ dilution rtol = 0.01
                @test state.tailings ≈ 100 atol = 0.5
            end
            @test isnan(call(:steady_ferrous, "joint_capacity"))
            # That form of the steady state holds because the biology of example 5 has no
            # decay, no maintenance, no inhibition, no limit by oxygen and one temperature.
            @test all(t -> isempty(intersect(keys(raw(t)["biology"]), ("decay", "maintenance", "Ki", "oxygen", "Ea"))), campaign.trials)
            @test result(example, :DECAY) == 0.0
            near = result(example, :CRITERION)[("50", "steady")]
            @test near[4].deviation < 30 && near[3].deviation < 10 && all(line -> line.deviation == 0, near[7:8])
            # The yield from the leachate and the yield from the residue are the same number.
            for name in ("50", "100alone"), element in ("Co", "Ni", "Zn"), t in (0.0, 7.0, 10.0, 14.0)
                @test call(:leachate_yield, name, "steady", element, t) ≈ call(:residue_yield, name, "steady", element, t) atol = 0.5
            end
            # Every trial is written from five days before day 0, every quarter of a day.
            @test countlines(joinpath(EXAMPLE_OUTPUT, "results.csv")) == 1 + 3 * 5 * 77
        end
    end
end
