# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Calibration of several tests together: one objective over several configurations, with
# parameters shared between tests or proper to one test, and groups of series that share
# the scale factor of their uncertainty.

"""
    Trial(name, problem)

One test of a [`JointProblem`](@ref): a [`CalibrationProblem`](@ref) (its configuration,
its observations, its interval and solver options; its own calibration parameters are
not used).
"""
struct Trial
    name::String
    problem::CalibrationProblem
end

Trial(name::AbstractString, problem::CalibrationProblem) = Trial(String(name), problem)

# Name of a series of a joint problem: the test, then the series.
series_label(trial::Trial, observation::Observation) = trial.name * ": " * observation.name

"""
    JointProblem(trials, parameters, links, groups; weighting = :estimated)

Calibration of several [`Trial`](@ref)s together. `parameters` are
[`CalibrationParameter`](@ref)s (their `path` and `targets` are not used); `links[i]`
lists the numbers that parameter `i` sets, as `(trial, path, offset, factor)`: the
number at `path` in the configuration of test `trial` (an index) takes
`offset + factor * value`, or the sum of the contributions of the parameters that set it.
A parameter shared between tests has a link in each; a parameter proper to a test, in
that test only. [`load_campaign`](@ref) builds the
problem from a file.

`groups` maps every series, named `"<test>: <series>"`, to the group whose scale factor
of uncertainty it shares. A group cannot mix units or kinds of observation operator. The
objective is that of [`CalibrationProblem`](@ref) over the residuals of all the tests:
with `weighting = :estimated`, one scale factor per group of at least 10 points, the
smaller groups keeping their given uncertainties. The tests are simulated on the
available threads.
"""
struct JointProblem <: AbstractCalibrationProblem
    trials::Vector{Trial}
    parameters::Vector{CalibrationParameter}
    links::Vector{Vector{Tuple{Int,String,Float64,Float64}}}
    groups::Vector{Pair{String,Vector{Int}}}
    weighting::Symbol
    function JointProblem(trials::Vector{Trial}, parameters::Vector{CalibrationParameter},
        links::Vector{Vector{Tuple{Int,String,Float64,Float64}}}, groups::AbstractDict;
        weighting::Symbol = :estimated)
        isempty(trials) && throw(ArgumentError("a joint problem needs at least one test"))
        allunique(t.name for t in trials) || throw(ArgumentError("duplicate test names"))
        allunique(p.name for p in parameters) || throw(ArgumentError("duplicate parameter names"))
        length(links) == length(parameters) || throw(ArgumentError("one list of links per parameter"))
        weighting in (:estimated, :reading) || throw(ArgumentError("weighting is `estimated` or `reading`"))
        for (p, list) in zip(parameters, links)
            isempty(list) && throw(ArgumentError("parameter \"$(p.name)\" sets no number of any test"))
            for (trial, path, _, _) in list
                1 <= trial <= length(trials) || throw(ArgumentError("parameter \"$(p.name)\": no test $trial"))
                locate(trials[trial].problem.config.raw, path)
            end
        end
        # The numbers that the parameters set take the values of the parameters, whether
        # these are calibrated or not: a configuration whose number differs from the value
        # of its parameter is rebuilt with that value.
        paths = trial_assignments(parameters, links, length(trials), [p.name => p.value for p in parameters])
        trials = map(zip(trials, paths)) do (trial, changes)
            problem = trial.problem
            changed = filter(changes) do (path, value)
                container, key = locate(problem.config.raw, path)
                container[key] != value
            end
            isempty(changed) && return trial
            config = with_values(problem.config, changed)
            Trial(trial.name, CalibrationProblem(config, problem.parameters, observations_at(problem, config, changed),
                problem.tspan, problem.options, problem.weighting))
        end
        return new(trials, parameters, links, group_positions(trials, groups), weighting)
    end
end

# Positions of the points of each group in the vector of residuals, from the map series to
# group. Every series is in one group; the series of a group have the same unit and the
# same kind of operator.
function group_positions(trials::Vector{Trial}, groups::AbstractDict)
    labels = [series_label(t, o) for t in trials for o in t.problem.observations]
    allunique(labels) || throw(ArgumentError("two series have the same name in a test"))
    unknown = setdiff(String.(keys(groups)), labels)
    isempty(unknown) || throw(ArgumentError("uncertainty groups: unknown series " * join(sort!(unknown), ", ")))
    missing_series = setdiff(labels, String.(keys(groups)))
    isempty(missing_series) || throw(ArgumentError("uncertainty groups: no group for " * join(missing_series, ", ")))
    result = Pair{String,Vector{Int}}[]
    kinds = Dict{String,Tuple{String,DataType}}()
    position = 0
    for trial in trials, observation in trial.problem.observations
        tspan = trial.problem.tspan
        count_points = count(t -> tspan[1] <= t * observation.time_factor <= tspan[2], observation.series.times)
        name = String(groups[series_label(trial, observation)])
        kind = (observation.series.unit, typeof(observation.operator))
        if haskey(kinds, name) && kinds[name] != kind
            throw(ArgumentError("uncertainty group \"$name\" mixes series of different units or operators " *
                                "($(kinds[name][1]), $(kinds[name][2]) and $(kind[1]), $(kind[2]))"))
        end
        kinds[name] = kind
        index = findfirst(g -> first(g) == name, result)
        index === nothing && (push!(result, name => Int[]); index = length(result))
        append!(last(result[index]), position+1:position+count_points)
        position += count_points
    end
    return result
end

# Values of the configuration of each test for the `name => value` pairs of the
# parameters: one list of `path => value` per test.
# A number that several parameters set is the sum of their contributions, a parameter that
# is not given contributing with its own value.
trial_assignments(problem::JointProblem, values) =
    trial_assignments(problem.parameters, problem.links, length(problem.trials), values)

function trial_assignments(parameters, all_links, count::Integer, values)
    given = Dict{String,Float64}()
    for (name, value) in values
        any(p -> p.name == name, parameters) || throw(ArgumentError("unknown calibration parameter \"$name\""))
        given[String(name)] = value
    end
    paths = [Pair{String,Float64}[] for _ in 1:count]
    seen = Set{Tuple{Int,String}}()
    for (p, links) in zip(parameters, all_links)
        haskey(given, p.name) || continue
        for (trial, path, _, _) in links
            (trial, path) in seen && continue
            push!(seen, (trial, path))
            total = sum(offset + factor * get(given, q.name, q.value)
                        for (q, others) in zip(parameters, all_links)
                        for (other_trial, other_path, offset, factor) in others
                        if other_trial == trial && other_path == path)
            push!(paths[trial], path => total)
        end
    end
    return paths
end

# Simulation of each test, on the available threads, `nothing` for a test that fails; and
# the observations of each test for these values (`observations_at`).
function simulate_trials(problem::JointProblem, values)
    paths = trial_assignments(problem, values)
    simulations = Vector{Union{Nothing,Simulation}}(nothing, length(problem.trials))
    observations = [trial.problem.observations for trial in problem.trials]
    Threads.@threads for i in eachindex(problem.trials)
        trial = problem.trials[i].problem
        config = isempty(paths[i]) ? trial.config : with_values(trial.config, paths[i])
        observations[i] = observations_at(trial, config, paths[i])
        simulations[i] = try
            Logging.with_logger(Logging.NullLogger()) do
                simulate(config, trial.tspan; trial.options...)
            end
        catch
            nothing
        end
    end
    return simulations, observations
end

"""
    simulate(problem::JointProblem, values) -> Vector{Simulation}

Simulation of each test of a joint problem with the given `name => value` pairs (the
other numbers keep the values of the configurations). Throws an error naming the test
whose simulation fails.
"""
function simulate(problem::JointProblem, values = Pair{String,Float64}[])
    simulations, _ = simulate_trials(problem, values)
    for (trial, simulation) in zip(problem.trials, simulations)
        simulation === nothing && error("the simulation of test \"$(trial.name)\" fails")
    end
    return collect(Simulation, simulations)
end

function series_residuals(problem::JointProblem, values)
    simulations, observations = simulate_trials(problem, values)
    any(isnothing, simulations) && return nothing
    return try
        reduce(vcat, [residuals(t.problem, s, o) for (t, s, o) in zip(problem.trials, simulations, observations)])
    catch error
        # A state that cannot be observed counts as a failed simulation.
        error isa InterruptException && rethrow()
        nothing
    end
end

series_names(problem::JointProblem) = [series_label(t, o) for t in problem.trials for o in t.problem.observations]

function deviations_at(problem::JointProblem, values)
    simulations, observations = simulate_trials(problem, values)
    for (trial, simulation) in zip(problem.trials, simulations)
        simulation === nothing && error("the simulation of test \"$(trial.name)\" fails")
    end
    return reduce(vcat, [[t.name * ": " * name => d for (name, d) in series_deviations(t.problem, s, o)]
                         for (t, s, o) in zip(problem.trials, simulations, observations)])
end

function residual_vector(problem::JointProblem, set::Vector{CalibrationParameter}, u::AbstractVector,
    fixed = Pair{String,Float64}[])
    values = vcat([p.name => natural(p, u[i]) for (i, p) in enumerate(set)], collect(fixed))
    parts = series_residuals(problem, values)
    parts === nothing && return nothing
    return vcat(reduce(vcat, parts; init = Float64[]), prior_residuals(problem, set, u, fixed))
end

observation_groups(problem::JointProblem) = problem.groups

point_count(problem::JointProblem) = sum(point_count(t.problem) for t in problem.trials)

"""
    gradient_method(problem::JointProblem) -> :finite_differences

The derivatives of a joint problem are taken by finite differences.
"""
function gradient_method(problem::JointProblem; quiet::Bool = false)
    quiet || @info "Derivatives of the residuals: finite differences (joint problem)"
    return :finite_differences
end

const CAMPAIGN_KEYS = ("trials", "parameters", "weighting", "uncertainty_groups")
const TRIAL_KEYS = ("name", "config", "tspan", "options")
const JOINT_PARAMETER_KEYS = ("name", "bounds", "scale", "value", "calibrate", "prior", "targets", "per_trial")
const TRIAL_OPTIONS = ("reltol", "abstol", "maxiters")

"""
    load_campaign(file) -> JointProblem

Joint problem described by a file:

```yaml
trials:
  - {name: A, config: a.yaml, tspan: [0, 14]}
  - {name: B, config: b.yaml, tspan: [0, 24], options: {reltol: 1.0e-4}}
weighting: estimated            # or reading
uncertainty_groups:             # every series in one group
  iron: ["A: iron", "B: iron"]
  sulfate: ["A: sulfate", "B: sulfate"]
parameters:
  - name: rate                  # shared: sets the same path in every test
    bounds: [1.0e-7, 1.0e-5]
    scale: log
    targets: [{path: solids/Pyrite/dissolution/k_ref}]
  - name: sulfur                # one parameter per test: sulfur[A], sulfur[B]
    per_trial: [A, B]
    bounds: [0.0, 1.5]
    scale: linear
    targets: [{path: solids/Pyrite/dissolution/coproducts/S(alpha)}]
    prior: {center: {A: 0.4, B: 0.6}, sd_relative: 0.2}
```

- The configurations are read relative to the file. Each needs its `observations`.
- `uncertainty_groups`: the series (`"<test>: <series>"`) that share a scale factor of
  their uncertainty; every series is in exactly one group. A group of less than 10
  points keeps its given uncertainties.
- A target applies to every test, or to one with `trial: <name>`; it sets the number at
  `path` to `offset + factor * value` (defaults 0 and 1), or to the sum of the
  contributions of the parameters that have a target on it. With `minimum`, an error is
  raised if the number can fall below it within the bounds of the parameters.
- `value`: value of the parameter, from which a calibration starts; by default the
  number at the path of the first target in the configuration of the first test
  concerned (with an offset or a factor, `value` is required). The numbers that the
  parameter sets take that value in every test, whether the parameter is calibrated or
  not (`calibrate: false`).
- `per_trial`: the parameter is repeated for each test listed, named `name[test]`, each
  setting the targets of its test only.
- `prior`: `{center, sd}` as in a single calibration (on a logarithmic scale the prior is
  on the log10 of the value and `sd` is in decades), or `{center, sd_relative}` on a
  linear scale (`sd = sd_relative * center`); `center` may be a mapping test to value for a
  parameter proper to each test.
"""
function load_campaign(file::AbstractString)
    raw = YAML.load_file(file)
    raw isa AbstractDict || throw(ArgumentError("campaign: the file must be a mapping"))
    known_keys(raw, CAMPAIGN_KEYS, "campaign")
    directory = dirname(abspath(file))
    trials = map(required(raw, "trials", "campaign")) do entry
        name = string(required(entry, "name", "campaign, trial"))
        context = "campaign, trial \"$name\""
        known_keys(entry, TRIAL_KEYS, context)
        config = load_config(normpath(joinpath(directory, string(required(entry, "config", context)))))
        tspan = Float64.(required(entry, "tspan", context))
        options = Dict{Symbol,Any}()
        for (key, value) in get(entry, "options", Dict())
            string(key) in TRIAL_OPTIONS || throw(ArgumentError("$context: unknown option \"$key\""))
            options[Symbol(key)] = value
        end
        problem = CalibrationProblem(config, CalibrationParameter[], load_observations(config),
            (tspan[1], tspan[2]), options, :estimated)
        Trial(name, problem)
    end
    names = [t.name for t in trials]
    parameters, links = CalibrationParameter[], Vector{Tuple{Int,String,Float64,Float64}}[]
    minima = Dict{Tuple{Int,String},Float64}()
    for entry in required(raw, "parameters", "campaign")
        name = string(required(entry, "name", "campaign, parameter"))
        context = "campaign, parameter \"$name\""
        known_keys(entry, JOINT_PARAMETER_KEYS, context)
        targets = map(required(entry, "targets", context)) do target
            known_keys(target, ("path", "trial", "offset", "factor", "minimum"), context * ", target")
            trial = option(target, "trial", nothing)
            trial === nothing || string(trial) in names || throw(ArgumentError("$context: unknown test \"$trial\""))
            (trial === nothing ? nothing : string(trial), string(required(target, "path", context)),
                Float64(option(target, "offset", 0.0)), Float64(option(target, "factor", 1.0)),
                Float64(option(target, "minimum", -Inf)))
        end
        isempty(targets) && throw(ArgumentError("$context: empty `targets`"))
        per_trial = option(entry, "per_trial", nothing)
        copies = per_trial === nothing ? [nothing] : [string(t) for t in per_trial]
        for trial in copies
            trial === nothing || trial in names || throw(ArgumentError("$context: unknown test \"$trial\""))
            full = trial === nothing ? name : "$name[$trial]"
            list = Tuple{Int,String,Float64,Float64}[]
            for (only_trial, path, offset, factor, minimum_value) in targets
                concerned = trial !== nothing ? [trial] : only_trial !== nothing ? [only_trial] : names
                trial !== nothing && only_trial !== nothing && only_trial != trial && continue
                for t in concerned
                    index = findfirst(==(t), names)
                    push!(list, (index, path, offset, factor))
                    isfinite(minimum_value) && (minima[(index, path)] = max(get(minima, (index, path), -Inf), minimum_value))
                end
            end
            isempty(list) && throw(ArgumentError("$context: no target for test \"$trial\""))
            push!(parameters, joint_parameter(entry, full, trial, list, trials, context))
            push!(links, list)
        end
    end
    # A number with a `minimum` stays above it whatever the values within the bounds.
    for ((trial, path), minimum_value) in minima
        lowest = sum(lowest_contribution(p, offset, factor) for (p, list) in zip(parameters, links)
                     for (other_trial, other_path, offset, factor) in list if other_trial == trial && other_path == path)
        lowest >= minimum_value - 1e-12 || throw(ArgumentError(
            "campaign: within the bounds of the parameters, \"$path\" of test \"$(names[trial])\" can fall to $lowest, below its minimum $minimum_value"))
    end
    groups = Dict{String,String}()
    for (group, members) in required(raw, "uncertainty_groups", "campaign")
        members isa AbstractVector || throw(ArgumentError("campaign: uncertainty group \"$group\" is a list of series"))
        for member in members
            haskey(groups, string(member)) && throw(ArgumentError(
                "campaign: series \"$member\" is in two uncertainty groups"))
            groups[string(member)] = string(group)
        end
    end
    return JointProblem(collect(Trial, trials), parameters, links, groups;
        weighting = Symbol(string(option(raw, "weighting", "estimated"))))
end

# A parameter of a campaign: bounds, scale, starting value and prior.
function joint_parameter(entry, name, trial, list, trials, context)
    bounds = required(entry, "bounds", context)
    lower, upper = Float64(bounds[1]), Float64(bounds[2])
    scale = string(option(entry, "scale", "log"))
    scale in ("log", "linear") || throw(ArgumentError("$context: scale is `log` or `linear`"))
    lower < upper || throw(ArgumentError("$context: the bounds must be increasing"))
    scale == "log" && lower <= 0 && throw(ArgumentError("$context: a logarithmic scale needs positive bounds"))
    value = if haskey(entry, "value")
        Float64(entry["value"])
    else
        first_trial, path, offset, factor = first(list)
        (offset == 0 && factor == 1) || throw(ArgumentError(
            "$context: give a `value` for a target with an offset or a factor"))
        container, key = locate(trials[first_trial].problem.config.raw, path)
        Float64(container[key])
    end
    lower <= value <= upper || throw(ArgumentError("$context: the starting value ($value) is outside the bounds"))
    prior = option(entry, "prior", nothing)
    if prior !== nothing
        known_keys(prior, ("center", "sd", "sd_relative"), context * ", prior")
        center = required(prior, "center", context)
        if center isa AbstractDict
            trial === nothing && throw(ArgumentError("$context: a center per test needs `per_trial`"))
            haskey(center, trial) || throw(ArgumentError("$context: no prior center for test \"$trial\""))
            center = center[trial]
        end
        center = Float64(center)
        if haskey(prior, "sd_relative")
            haskey(prior, "sd") && throw(ArgumentError("$context: give `sd` or `sd_relative`, not both"))
            scale == "linear" || throw(ArgumentError("$context: `sd_relative` is for a linear scale"))
            sd = Float64(prior["sd_relative"]) * center
        else
            sd = Float64(required(prior, "sd", context))
        end
        sd > 0 && (scale == "linear" || center > 0) || throw(ArgumentError(
            "$context: the prior needs a positive `sd`, and a positive `center` on a logarithmic scale"))
        prior = (center, sd)
    end
    return CalibrationParameter(name, "", lower, upper, scale == "log", value,
        Bool(option(entry, "calibrate", true)), prior)
end
