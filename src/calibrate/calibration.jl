# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Calibration and sensitivity analysis of a model described by a configuration file.
# A parameter is a number of the configuration, designated by its path; the model is
# rebuilt from the configuration for every set of values.

"""
    AbstractCalibrationProblem

A problem that [`calibrate`](@ref), [`multistart`](@ref), [`likelihood_profile`](@ref),
[`calibration_objective`](@ref), [`morris`](@ref) and [`sobol`](@ref) accept: one model
([`CalibrationProblem`](@ref)) or several tests calibrated together ([`JointProblem`](@ref)).
A subtype has the fields `parameters` (a vector of [`CalibrationParameter`](@ref)) and
`weighting`, and implements:

- `residual_vector(problem, set, u, fixed)`: weighted residuals of all its observations
  then of the priors, for the transformed values `u` of the parameters `set` and the
  `name => value` pairs `fixed`; `nothing` when a simulation fails;
- `observation_groups(problem)`: groups of observations that share a scale factor, as
  `name => positions` in the vector of residuals;
- `series_residuals(problem, values)`: weighted residuals of each observed series for the
  `name => value` pairs (`nothing` when a simulation fails), and `series_names(problem)`;
- `deviations_at(problem, values)`: root mean square deviation of each series;
- `gradient_method(problem)`.
"""
abstract type AbstractCalibrationProblem end

"""
    CalibrationParameter

A number of the configuration that is calibrated or varied.

- `name`.
- `path`: where it is in the configuration, keys separated by `/`; an entry of a list is
  designated by its `name` (`solids/Pyrite/dissolution/k_ref`) or, for a constant that is
  replaced, by its `species` (`logk_overrides/Jarosite(H)/log_k`), as in a file that
  extends another.
- `lower`, `upper`: bounds.
- `log`: the parameter is varied on a logarithmic scale.
- `value`: value in the configuration.
- `calibrate`: `false` for a parameter that is fixed in the calibration and only varied
  in the sensitivity analysis.
- `targets`: empty, or a list of `(path, offset, factor)`: the parameter is then not one
  number of the configuration but sets several, each to `offset + factor * value` (a
  quantity shared between two solids, for instance). `path` is empty in that case.
  Several parameters can have a target on the same number: it then takes the sum of
  their contributions (a quantity shared between three solids by two parameters). In a
  file, a target can give a `minimum`: an error is raised if the number can fall below it
  for some values of the parameters within their bounds (a remainder that must stay
  positive).
- `prior`: `nothing`, or `(center, sd)` of a Gaussian prior: on `log10(value / center)`
  for a logarithmic scale, on `value - center` for a linear one. In a file, a linear
  parameter can give `sd_relative` instead of `sd` (`sd = sd_relative * center`). It adds the residual
  `deviation / sd` to the objective of the calibration.
"""
struct CalibrationParameter
    name::String
    path::String
    lower::Float64
    upper::Float64
    log::Bool
    value::Float64
    calibrate::Bool
    prior::Union{Nothing,Tuple{Float64,Float64}}
    targets::Vector{Tuple{String,Float64,Float64}}
end

CalibrationParameter(name, path, lower, upper, log, value, calibrate, prior) =
    CalibrationParameter(name, path, lower, upper, log, value, calibrate, prior, Tuple{String,Float64,Float64}[])

# Numbers of the configuration set by a value of the parameter: its path, or each of its
# targets with `offset + factor * value`.
assignments(p::CalibrationParameter, value::Real) = isempty(p.targets) ? [p.path => value] :
    [path => offset + factor * value for (path, offset, factor) in p.targets]

# Numbers of the configuration for the `name => value` pairs: the path of each parameter, or
# each of its targets. A number that several parameters target is the sum of their
# contributions, a parameter that is not given contributing with its own value.
function configuration_values(parameters::AbstractVector{CalibrationParameter}, values)
    given = Dict{String,Float64}()
    for (name, value) in values
        any(p -> p.name == name, parameters) || throw(ArgumentError("unknown calibration parameter \"$name\""))
        given[String(name)] = value
    end
    result, seen = Pair{String,Float64}[], Set{String}()
    for p in parameters
        haskey(given, p.name) || continue
        for (path, _) in assignments(p, given[p.name])
            path in seen && continue
            push!(seen, path)
            total = sum(value for q in parameters for (other, value) in assignments(q, get(given, q.name, q.value))
                        if other == path)
            push!(result, path => total)
        end
    end
    return result
end

# Lowest contribution `offset + factor * value` of a parameter within its bounds.
lowest_contribution(p::CalibrationParameter, offset, factor) = offset + min(factor * p.lower, factor * p.upper)

prior_residual(p::CalibrationParameter, value) =
    (p.log ? log10(value / p.prior[1]) : value - p.prior[1]) / p.prior[2]

transformed(p::CalibrationParameter, value::Real) = p.log ? log(value) : float(value)
natural(p::CalibrationParameter, u::Real) = p.log ? exp(u) : float(u)

# Entry of a nested configuration designated by a path. Returns the container and the key.
function locate(raw, path::AbstractString)
    keys_list = split(path, '/')
    container = raw
    for (position, key) in enumerate(keys_list)
        last_key = position == length(keys_list)
        if container isa AbstractVector
            index = findfirst(item -> entry_name(item) == key, container)
            index === nothing && throw(ArgumentError("configuration path \"$path\": no entry named \"$key\""))
            last_key && return container, index
            container = container[index]
        elseif container isa AbstractDict
            haskey(container, key) || throw(ArgumentError("configuration path \"$path\": no key \"$key\""))
            last_key && return container, String(key)
            container = container[key]
        else
            throw(ArgumentError("configuration path \"$path\": \"$key\" is not in a mapping or a list"))
        end
    end
end

"""
    with_values(config, values) -> ModelConfig

Configuration rebuilt with other values: `values` is a list `path => value`, the paths
being those of [`CalibrationParameter`](@ref). The thermodynamic database is not read
again.
"""
function with_values(config::ModelConfig, values)
    raw = deepcopy(config.raw)
    for (path, value) in values
        container, key = locate(raw, path)
        container[key] = value
    end
    # The warnings of the first construction are not repeated at every rebuild.
    return Logging.with_logger(Logging.NullLogger()) do
        build_config(raw, config.path; database = config.database)
    end
end

"""
    CalibrationProblem(config, tspan; simulate_options...)

Calibration problem of a configuration file: its `calibration` section gives the
parameters, its `observations` section the measured series.

```yaml
calibration:
  parameters:
    - {name: sulfide, path: solids/Pyrite/dissolution/k_ref, bounds: [1.0e-3, 1.0], scale: log}
    - {name: yield, path: solids/Pyrite/dissolution/coproducts/S(alpha), bounds: [0.0, 0.72],
       scale: linear, calibrate: false}
    # A quantity shared between two solids: the parameter sets several numbers.
    - name: cobalt
      value: 48.0
      bounds: [0.0, 96.0]
      scale: linear
      targets:
        - {path: solids/Sulfide/formula/Co, factor: 5.2e-5}
        - {path: solids/Pyrite/formula/Co, offset: 9.8e-3, factor: -8.3e-5}
```

A parameter can carry a Gaussian prior, `prior: {center: 2.76, sd: 0.3}`: see
[`CalibrationParameter`](@ref).

`weighting` (key of the `calibration` section, `estimated` by default) sets the
uncertainty of the observations:

- `reading`: the uncertainty given with each point. The objective is the sum of the
  squares of the weighted residuals `z = (model - measurement) / uncertainty`.
- `estimated`: one scale factor `s_k >= 1` per group of observations (the `group` of a
  series, by default the series itself) multiplies the uncertainties of its points. It
  is estimated from the residuals, `s_k^2 = max(1, SSR_k / n_k)` with `SSR_k` the sum of
  `z^2` over the `n_k` points of the group, which gives the concentrated likelihood: the
  objective is `sum_k (n_k ln(s_k^2) + SSR_k / s_k^2)`, that is `sum_k n_k ln(SSR_k / n_k)`
  up to a constant when the model does not fit within the given uncertainties. These
  remain a floor (`s_k = 1`), and a group of less than 10 points keeps its uncertainties.

The residuals of the priors add to the objective in both cases.
"""
struct CalibrationProblem <: AbstractCalibrationProblem
    config::ModelConfig
    parameters::Vector{CalibrationParameter}
    observations::Vector{Observation}
    tspan::Tuple{Float64,Float64}
    options::Dict{Symbol,Any}
    weighting::Symbol
end

const PARAMETER_KEYS = ("name", "path", "bounds", "scale", "calibrate", "prior", "value", "targets")
const CALIBRATION_KEYS = ("parameters", "weighting")

function CalibrationProblem(config::ModelConfig, tspan::Tuple{<:Real,<:Real}; options...)
    section = get(config.sections, "calibration", nothing)
    section isa AbstractDict && haskey(section, "parameters") || throw(ArgumentError(
        "the configuration has no `calibration` section with `parameters`"))
    known_keys(section, CALIBRATION_KEYS, "calibration")
    weighting = Symbol(string(option(section, "weighting", "estimated")))
    weighting in (:estimated, :reading) || throw(ArgumentError(
        "calibration: weighting is `estimated` or `reading`"))
    minima = Dict{String,Float64}()
    parameters = map(section["parameters"]) do entry
        name = string(required(entry, "name", "calibration parameter"))
        context = "calibration parameter \"$name\""
        known_keys(entry, PARAMETER_KEYS, context)
        targets = Tuple{String,Float64,Float64}[]
        if haskey(entry, "targets")
            # A parameter that sets several numbers of the configuration.
            haskey(entry, "path") && throw(ArgumentError("$context: give `path` or `targets`, not both"))
            for target in entry["targets"]
                known_keys(target, ("path", "offset", "factor", "minimum"), context * ", target")
                target_path = string(required(target, "path", context))
                locate(config.raw, target_path)
                haskey(target, "minimum") && (minima[target_path] =
                    max(get(minima, target_path, -Inf), Float64(target["minimum"])))
                push!(targets, (target_path, Float64(option(target, "offset", 0.0)), Float64(option(target, "factor", 1.0))))
            end
            isempty(targets) && throw(ArgumentError("$context: empty `targets`"))
            path = ""
            value = Float64(required(entry, "value", context))
        else
            haskey(entry, "value") && throw(ArgumentError(
                "$context: `value` goes with `targets`; with `path` the value is that of the configuration"))
            path = string(required(entry, "path", context))
            container, key = locate(config.raw, path)
            value = Float64(container[key])
        end
        bounds = required(entry, "bounds", context)
        lower, upper = Float64(bounds[1]), Float64(bounds[2])
        scale = string(option(entry, "scale", "log"))
        scale in ("log", "linear") || throw(ArgumentError("$context: scale is `log` or `linear`"))
        lower < upper || throw(ArgumentError("$context: the bounds must be increasing"))
        scale == "log" && lower <= 0 && throw(ArgumentError("$context: a logarithmic scale needs positive bounds"))
        lower <= value <= upper || throw(ArgumentError(
            "$context: the value of the configuration ($value) is outside its bounds"))
        prior = option(entry, "prior", nothing)
        if prior !== nothing
            known_keys(prior, ("center", "sd", "sd_relative"), context * ", prior")
            center = Float64(required(prior, "center", context))
            if haskey(prior, "sd_relative")
                haskey(prior, "sd") && throw(ArgumentError("$context: give `sd` or `sd_relative`, not both"))
                scale == "linear" || throw(ArgumentError("$context: `sd_relative` is for a linear scale"))
                prior = (center, Float64(prior["sd_relative"]) * center)
            else
                prior = (center, Float64(required(prior, "sd", context)))
            end
            prior[2] > 0 && (scale == "linear" || prior[1] > 0) || throw(ArgumentError(
                "$context: the prior needs a positive `sd`, and a positive `center` on a logarithmic scale"))
        end
        CalibrationParameter(name, path, lower, upper, scale == "log", value,
            Bool(option(entry, "calibrate", true)), prior, targets)
    end
    allunique(p.name for p in parameters) || throw(ArgumentError("duplicate calibration parameters"))
    # A number designated by the `path` of a parameter belongs to that parameter alone.
    for p in parameters, q in parameters
        isempty(p.targets) && p !== q && any(==(p.path), first.(assignments(q, q.value))) && throw(ArgumentError(
            "calibration parameters \"$(p.name)\" and \"$(q.name)\" set the same number; use `targets` to share it"))
    end
    # A number with a `minimum` stays above it whatever the values within the bounds.
    for (path, minimum_value) in minima
        lowest = sum(lowest_contribution(p, offset, factor) for p in parameters
                     for (other, offset, factor) in p.targets if other == path)
        lowest >= minimum_value - 1e-12 || throw(ArgumentError(
            "calibration: within the bounds of the parameters, \"$path\" can fall to $lowest, below its minimum $minimum_value"))
    end
    # The numbers set by parameters with targets take the values that their `value` gives.
    linked = configuration_values(map(identity, filter(p -> !isempty(p.targets), parameters)),
        [p.name => p.value for p in parameters if !isempty(p.targets)])
    isempty(linked) || (config = with_values(config, linked))
    return CalibrationProblem(config, parameters, load_observations(config),
        (Float64(tspan[1]), Float64(tspan[2])), Dict{Symbol,Any}(options), weighting)
end

# Groups of observations that share a scale factor: name and positions of their points in
# the vector of residuals.
function observation_groups(problem::CalibrationProblem)
    groups = Pair{String,Vector{Int}}[]
    position = 0
    for observation in problem.observations
        count_points = count(t -> problem.tspan[1] <= t * observation.time_factor <= problem.tspan[2],
            observation.series.times)
        index = findfirst(g -> first(g) == observation.group, groups)
        index === nothing && (push!(groups, observation.group => Int[]); index = length(groups))
        append!(last(groups[index]), position+1:position+count_points)
        position += count_points
    end
    return groups
end

# Smallest group of observations whose scale factor is estimated from its residuals.
const MIN_ESTIMATED_POINTS = 10

"""
    concentrate(problem, z) -> (objective, scales, weighted)

Objective of the calibration for the residuals `z` (those of the observations, weighted
by their given uncertainties, then those of the priors), scale factor of each group of
observations and residuals divided by these factors. See [`CalibrationProblem`](@ref).
"""
function concentrate(problem::AbstractCalibrationProblem, z::AbstractVector)
    groups = observation_groups(problem)
    weighted = collect(float.(z))
    scales = ones(length(groups))
    objective = zero(eltype(weighted))
    observed = 0
    for (k, (_, positions)) in enumerate(groups)
        ssr = sum(abs2, view(z, positions); init = zero(eltype(weighted)))
        observed += length(positions)
        # A variance is not estimated from a few points: their uncertainty is kept.
        if problem.weighting === :estimated && length(positions) >= MIN_ESTIMATED_POINTS
            variance = max(ForwardDiff.value(ssr) / length(positions), 1.0)
            scales[k] = sqrt(variance)
            objective += length(positions) * log(variance) + ssr / variance
            weighted[positions] ./= scales[k]
        else
            objective += ssr
        end
    end
    objective += sum(abs2, view(z, observed+1:length(z)); init = zero(eltype(weighted)))
    return objective, scales, weighted
end

# Residuals of the priors of the parameters `set` at the transformed values `u`, then of
# the parameters kept fixed at given values: a profile on a parameter keeps its prior.
function prior_residuals(problem::AbstractCalibrationProblem, set::Vector{CalibrationParameter}, u::AbstractVector, fixed)
    free = [prior_residual(p, natural(p, u[i])) for (i, p) in enumerate(set) if p.prior !== nothing]
    held = [prior_residual(p, value) for (name, value) in fixed for p in problem.parameters
            if p.name == name && p.prior !== nothing]
    return vcat(free, held)
end

calibrated(problem::AbstractCalibrationProblem) = [p for p in problem.parameters if p.calibrate]
point_count(problem::CalibrationProblem) = sum(count(t -> problem.tspan[1] <= t * o.time_factor <= problem.tspan[2],
        o.series.times) for o in problem.observations)

"""
    simulate(problem::CalibrationProblem, values) -> Simulation

Simulation of the model of a calibration problem with the given `name => value` pairs
(the other parameters keep the value of the configuration).
"""
simulate(problem::CalibrationProblem, values = Pair{String,Float64}[]) = first(observed_simulation(problem, values))

# Observations of a problem whose configuration takes other values at the given paths. The
# series are those read at the construction; the operators are read again when a number
# of the `observations` section changes (the threshold of an induction time).
function observations_at(problem::CalibrationProblem, config::ModelConfig, paths)
    any(startswith(first(path), "observations/") for path in paths) || return problem.observations
    return [Observation(o.name, operator, o.series, o.sigma, o.time_factor, o.group)
            for (o, operator) in zip(problem.observations, observation_operators(config))]
end

# Simulation for the given `name => value` pairs, and the observations to compare it with.
function observed_simulation(problem::CalibrationProblem, values)
    paths = configuration_values(problem.parameters, values)
    config = isempty(paths) ? problem.config : with_values(problem.config, paths)
    simulation = Logging.with_logger(Logging.NullLogger()) do
        simulate(config, problem.tspan; problem.options...)
    end
    return simulation, observations_at(problem, config, paths)
end

"""
    residuals(problem, simulation) -> Vector{Vector{Float64}}

Weighted residuals `(model - measurement) / uncertainty` of each observed series, for the
points inside the simulated interval. `observations` are those of the problem, or the
same with the operators of other values of the configuration.
"""
function residuals(problem::CalibrationProblem, simulation::Simulation, observations = problem.observations)
    return map(observations) do observation
        series = observation.series
        times = series.times .* observation.time_factor
        inside = findall(t -> problem.tspan[1] <= t <= problem.tspan[2], times)
        # All the times at once: an operator can share a computation between them.
        (observe(observation.operator, simulation, times[inside]) .- series.values[inside]) ./ observation.sigma[inside]
    end
end

# Weighted residuals for the transformed values `u` of the parameters `set`; `nothing`
# when the simulation fails.
function residual_vector(problem::CalibrationProblem, set::Vector{CalibrationParameter}, u::AbstractVector,
    fixed = Pair{String,Float64}[])
    values = vcat([p.name => natural(p, u[i]) for (i, p) in enumerate(set)], collect(fixed))
    parts = series_residuals(problem, values)
    parts === nothing && return nothing
    return vcat(reduce(vcat, parts), prior_residuals(problem, set, u, fixed))
end

"""
    calibration_objective(problem, values) -> Float64

Objective of the calibration for the given values (`name => value`) of the calibrated
parameters, those that are not given keeping the value of the configuration: the
concentrated likelihood or the weighted sum of squares, priors included. `NaN` when the
simulation fails. Used to evaluate again a calibrated set with other solver options.
"""
function calibration_objective(problem::AbstractCalibrationProblem, values = Pair{String,Float64}[])
    set = calibrated(problem)
    given = Dict(String(name) => Float64(value) for (name, value) in values)
    unknown = setdiff(keys(given), [p.name for p in set])
    isempty(unknown) || throw(ArgumentError("not calibrated parameters: " * join(sort!(collect(unknown)), ", ")))
    z = residual_vector(problem, set, [transformed(p, get(given, p.name, p.value)) for p in set])
    return z === nothing ? NaN : first(concentrate(problem, z))
end

"""
    CalibrationResult

- `parameters`: calibrated parameters; `values`: their values; `initial`: starting values.
- `objective`, `initial_objective`: sum of the squared weighted residuals.
- `series`: per observed series, `name => (rms, weighted, count)`, with the root mean
  square deviation in the unit of the measurement and the sum of its squared weighted
  residuals.
- `intervals`: 95 % confidence interval of each parameter, from the linearised model at
  the optimum, with the variance of the residuals estimated by `objective / (n - p)`.
- `at_bound`: the parameter ended on a bound.
- `correlation`: correlation matrix of the estimates (transformed scale).
- `points`, `aic`, `bic`: number of points and information criteria,
  `n ln(objective / n) + 2 p` and `n ln(objective / n) + p ln(n)`.
- `gradient`: method used for the derivatives; `evaluations`: number of simulations.
- `scales`, `weighting`: with `weighting == :estimated`, factor by which the given
  uncertainties of each group of observations are multiplied (1 when the model fits
  within them). `objective` is then the concentrated likelihood, `aic` and `bic` are
  `objective + 2 q` and `objective + q ln(n)` with `q` the number of parameters plus the
  number of scale factors above 1, and the intervals need no further scaling.
"""
struct CalibrationResult
    parameters::Vector{CalibrationParameter}
    values::Vector{Float64}
    initial::Vector{Float64}
    objective::Float64
    initial_objective::Float64
    series::Vector{Pair{String,NamedTuple{(:rms, :weighted, :count),Tuple{Float64,Float64,Int}}}}
    intervals::Vector{Tuple{Float64,Float64}}
    at_bound::Vector{Bool}
    correlation::Matrix{Float64}
    points::Int
    aic::Float64
    bic::Float64
    gradient::Symbol
    evaluations::Int
    converged::Bool
    scales::Vector{Pair{String,Float64}}
    weighting::Symbol
end

"""
    series_deviations(problem, simulation)

Per observed series: root mean square deviation in the unit of the measurement, sum of
the squared weighted residuals and number of points.
"""
function series_deviations(problem::CalibrationProblem, simulation::Simulation, observations = problem.observations)
    weighted = residuals(problem, simulation, observations)
    return map(zip(observations, weighted)) do (observation, values)
        result = deviation(observation.operator, simulation, observation.series;
            time_factor = observation.time_factor)
        observation.name => (rms = result.rms, weighted = sum(abs2, values), count = length(values))
    end
end

"""
    gradient_method(problem) -> Symbol

Method used for the derivatives of the residuals: `:finite_differences`, or
`:forwarddiff` when automatic differentiation through the simulation is exact, that is
when every calibrated parameter is a parameter of the stoichiometry of the model
(`model.parameter_names`), the model has no pH controller, the simulation at the values
of the configuration meets no event whose date depends on the state (a solid that
appears or is exhausted, a frozen component) and every observation operator can be read
on a state without solving the speciation again. The choice is logged with its reasons.
"""
function gradient_method(problem::CalibrationProblem; quiet::Bool = false)
    model = ReactorModel(problem.config)
    reasons = String[]
    stoichiometric = all(p -> stoichiometry_parameter(model, p) !== nothing, calibrated(problem))
    stoichiometric || push!(reasons, "a calibrated parameter is not a coefficient of the stoichiometry")
    any(e -> e isa Controller, model.events) && push!(reasons, "the model has a pH controller")
    all(o -> differentiable(o.operator), problem.observations) ||
        push!(reasons, "an observation operator solves the speciation again")
    if isempty(reasons)
        events = unique(e.kind for e in simulate(problem).events
                        if e.kind ∉ (:addition, :withdrawal) && e.time > problem.tspan[1])
        isempty(events) || push!(reasons, "the date of an event depends on the state (" *
                                          join(events, ", ") * ")")
    end
    method = isempty(reasons) ? :forwarddiff : :finite_differences
    quiet || @info(isempty(reasons) ?
                   "Derivatives of the residuals: automatic differentiation (ForwardDiff) through the simulation" :
                   "Derivatives of the residuals: finite differences, because " * join(reasons, "; "))
    return method
end

# Position of a calibration parameter among the stoichiometry parameters of the model
# (the coefficient of a coproduct), or `nothing`.
function stoichiometry_parameter(model::ReactorModel, p::CalibrationParameter)
    occursin("/coproducts/", p.path) || return nothing
    return findfirst(name -> endswith(name, " / " * last(split(p.path, '/'))), model.parameter_names)
end

# Operators that read a state vector directly, without solving the speciation.
differentiable(::ObservationOperator) = false
differentiable(operator::TotalConcentration) = true
differentiable(::SolidConversion) = true
differentiable(::SolidAmount) = true

function observe_state(operator::TotalConcentration, model::ReactorModel, u)
    total = sum(u[c] for c in operator.components)
    return operator.offset + operator.scale * (operator.extensive ? total : total / exp(u[model.layout.water]))
end
observe_state(operator::SolidAmount, model::ReactorModel, u) = operator.offset + operator.scale *
    u[model.layout.solid_amount[solid_index(model.solids, operator.solid)]]
observe_state(operator::SolidConversion, model::ReactorModel, u) = operator.scale *
    (1 - u[model.layout.solid_amount[solid_index(model.solids, operator.solid)]] /
         model.solids[solid_index(model.solids, operator.solid)].initial)

# Residuals differentiated by ForwardDiff: the calibrated parameters are stoichiometric.
function differentiated_residuals(problem::CalibrationProblem, set::Vector{CalibrationParameter}, u::AbstractVector,
    fixed = Pair{String,Float64}[])
    paths = configuration_values(problem.parameters, fixed)
    model = ReactorModel(isempty(paths) ? problem.config : with_values(problem.config, paths))
    theta = Vector{eltype(u)}(model.parameters)
    for (i, p) in enumerate(set)
        theta[stoichiometry_parameter(model, p)] = natural(p, u[i])
    end
    times = sort!(unique!([t * o.time_factor for o in problem.observations for t in o.series.times
                           if problem.tspan[1] <= t * o.time_factor <= problem.tspan[2]]))
    simulation = Logging.with_logger(Logging.NullLogger()) do
        simulate(model, problem.tspan; parameters = theta, saveat = times, problem.options...)
    end
    state(t) = simulation.solution.u[findfirst(==(t), simulation.solution.t)]
    values = eltype(u)[]
    for observation in problem.observations
        series = observation.series
        for (time, value, sigma) in zip(series.times, series.values, observation.sigma)
            t = time * observation.time_factor
            problem.tspan[1] <= t <= problem.tspan[2] || continue
            push!(values, (observe_state(observation.operator, model, state(t)) - value) / sigma)
        end
    end
    return vcat(values, prior_residuals(problem, set, u, fixed))
end

# Steps of the finite differences tried in turn, as multiples of `step`, when the
# simulation at a shifted point fails.
const STEP_FACTORS = (1.0, 2.0, 0.5, -1.0, 3.0, -2.0)

# Residuals and their Jacobian with respect to the transformed parameters, and the number
# of simulations. By finite differences, a simulation that fails at a shifted point does
# not stop the calibration: the derivative is taken with another step (`STEP_FACTORS`),
# kept within the bounds. The residuals are `nothing` when the simulation fails at the
# point itself, or at the shifted points of a parameter for every step.
function residual_jacobian(problem, set, u, lower, upper, method, fixed, step)
    if method === :forwarddiff
        r = differentiated_residuals(problem, set, u, fixed)
        isempty(u) && return r, zeros(length(r), 0), 1
        return r, ForwardDiff.jacobian(v -> differentiated_residuals(problem, set, v, fixed), u), 2
    end
    r = residual_vector(problem, set, u, fixed)
    cost = 1
    r === nothing && return nothing, nothing, cost
    jacobian = zeros(length(r), length(u))
    for j in eachindex(u)
        found = false
        for factor in STEP_FACTORS
            h = factor * step * max(abs(u[j]), 1.0)
            if factor == 1
                # Step towards the inside of the bounds.
                u[j] + h > upper[j] && (h = -h)
            else
                lower[j] <= u[j] + h <= upper[j] || continue
            end
            shifted = copy(u)
            shifted[j] += h
            other = residual_vector(problem, set, shifted, fixed)
            cost += 1
            other === nothing && continue
            jacobian[:, j] .= (other .- r) ./ h
            found = true
            break
        end
        found || return nothing, nothing, cost
    end
    return r, jacobian, cost
end

# Pattern search on the transformed parameters, within the bounds: each parameter is
# moved in turn by plus or minus its step, an improvement is taken at once, and the step
# is halved after a sweep without improvement. Returns the point, its objective and the
# number of evaluations.
function compass_search(evaluate, u::Vector{Float64}, objective::Float64, lower, upper;
    first_step::Real = 0.05, last_step::Real = 0.003, maxevaluations::Integer = 60 * length(u))
    u = copy(u)
    fraction, evaluations = float(first_step), 0
    while fraction >= last_step && evaluations < maxevaluations
        improved = false
        for j in eachindex(u), direction in (1, -1)
            trial = copy(u)
            trial[j] = clamp(u[j] + direction * fraction * (upper[j] - lower[j]), lower[j], upper[j])
            trial[j] == u[j] && continue
            value = evaluate(trial)
            evaluations += 1
            if value < objective
                u, objective, improved = trial, value, true
                break
            end
        end
        improved || (fraction /= 2)
    end
    return u, objective, evaluations
end

"""
    calibrate(problem; start = nothing, fixed = [], gradient = :auto, maxiters = 40,
              step = 1e-3, tolerance = 1e-5, polish = false, quiet = false) -> CalibrationResult

Weighted least squares calibration of the parameters of a [`CalibrationProblem`](@ref) by
the Levenberg-Marquardt method, within their bounds and on their scale (logarithmic or
linear).

- `start`: starting values (`name => value`), by default those of the configuration.
- `fixed`: `name => value` pairs kept fixed (used by the likelihood profiles).
- `gradient`: `:auto` ([`gradient_method`](@ref)), `:finite_differences` or `:forwarddiff`.
- `step`: relative step of the finite differences on the transformed parameters.
- `polish`: after the Levenberg-Marquardt iterations, a pattern search without
  derivatives (each parameter moved in turn by a step that is halved when nothing
  improves, from 5 % to 0.3 % of the width of its bounds). It costs about a hundred
  simulations and is meant for objectives too rough for finite differences, as when an
  observation is a staircase (reagent added by a controller).

A simulation that fails counts as a rejected step. By finite differences, a simulation
that fails at a shifted point is run again with another step (twice, half, the opposite
of `step`, ...); the calibration stops only if every step fails for a parameter.
"""
function calibrate(problem::AbstractCalibrationProblem; start = nothing, fixed = Pair{String,Float64}[],
    gradient::Symbol = :auto, maxiters::Integer = 40, step::Real = 1e-3, tolerance::Real = 1e-5,
    polish::Bool = false, quiet::Bool = false)
    fixed_names = Set(first.(collect(fixed)))
    set = [p for p in calibrated(problem) if p.name ∉ fixed_names]
    fixed = collect(Pair{String,Float64}, fixed)
    initial = Dict(p.name => p.value for p in set)
    start === nothing || merge!(initial, Dict(start))
    lower = [transformed(p, p.lower) for p in set]
    upper = [transformed(p, p.upper) for p in set]
    u = clamp.([transformed(p, initial[p.name]) for p in set], lower, upper)
    method = gradient === :auto ? gradient_method(problem; quiet) : gradient
    evaluations = 0
    # Residuals at a point, or `nothing` when the simulation fails.
    residuals_at = trial -> method === :forwarddiff ? differentiated_residuals(problem, set, trial, fixed) :
                            residual_vector(problem, set, trial, fixed)
    # Residuals and Jacobian divided by the scale factors of the groups at the point.
    linearise = point -> begin
        r, jacobian, cost = residual_jacobian(problem, set, point, lower, upper, method, fixed, step)
        r === nothing && return nothing, nothing, Inf, Float64[], cost
        value, scales, weighted = concentrate(problem, r)
        for (k, (_, positions)) in enumerate(observation_groups(problem))
            jacobian[positions, :] ./= scales[k]
        end
        return weighted, jacobian, value, scales, cost
    end

    r, jacobian, objective, scales, cost = linearise(u)
    evaluations += cost
    r === nothing && error("the simulation fails at the starting values of the calibration")
    initial_objective = objective
    damping = 1e-2
    converged = isempty(set)
    for iteration in 1:(isempty(set) ? 0 : maxiters)
        normal = jacobian' * jacobian
        gradient_vector = jacobian' * r
        accepted = false
        for _ in 1:12
            system = normal + damping * Diagonal(max.(diag(normal), 1e-12))
            trial = clamp.(u .- system \ gradient_vector, lower, upper)
            candidate = residuals_at(trial)
            evaluations += 1
            value = candidate === nothing ? Inf : first(concentrate(problem, candidate))
            if value < objective
                change = objective - value
                moved = maximum(abs, trial .- u)
                u = trial
                converged = change < tolerance * max(abs(objective), 1.0) || moved < 1e-6
                damping = max(damping / 3, 1e-9)
                accepted = true
                break
            end
            damping *= 5
        end
        accepted || (converged = true)
        r, jacobian, objective, scales, cost = linearise(u)
        evaluations += cost
        r === nothing && error("the simulation fails at an accepted point of the calibration")
        quiet || @info "Calibration, iteration $iteration: objective $(round(objective; sigdigits = 6))" values =
            join(("$(p.name) = $(round(natural(p, u[i]); sigdigits = 4))" for (i, p) in enumerate(set)), ", ")
        converged && break
    end

    if polish && !isempty(set)
        evaluate = trial -> begin
            candidate = residuals_at(trial)
            candidate === nothing ? Inf : first(concentrate(problem, candidate))
        end
        u, objective, cost = compass_search(evaluate, u, objective, lower, upper)
        evaluations += cost
        quiet || @info "Calibration, pattern search: objective $(round(objective; sigdigits = 6))"
        r, jacobian, objective, scales, cost = linearise(u)
        evaluations += cost
        r === nothing && error("the simulation fails at the point found by the pattern search")
    end

    # Back on the natural scale, a value on a bound is exactly the bound.
    values = [clamp(natural(p, u[i]), p.lower, p.upper) for (i, p) in enumerate(set)]
    groups = observation_groups(problem)
    n, count = sum(length ∘ last, groups; init = 0), length(set)
    at_bound = [u[i] <= lower[i] + 1e-9 || u[i] >= upper[i] - 1e-9 for i in eachindex(u)]
    # Covariance of the estimates on the transformed scale, free parameters only. With the
    # given uncertainties the variance of the residuals is estimated by objective / (n - p);
    # with estimated scale factors it is already in the weights.
    free = findall(!, at_bound)
    covariance = fill(NaN, count, count)
    estimated = problem.weighting === :estimated
    if !isempty(free) && n > count
        information = jacobian[:, free]' * jacobian[:, free]
        if rank(information) == length(free)
            covariance[free, free] .= inv(information) .* (estimated ? n / (n - count) : objective / (n - count))
        end
    end
    intervals = map(enumerate(set)) do (i, p)
        deviation_value = sqrt(covariance[i, i])
        isfinite(deviation_value) || return (NaN, NaN)
        (natural(p, max(u[i] - 1.96 * deviation_value, lower[i])), natural(p, min(u[i] + 1.96 * deviation_value, upper[i])))
    end
    spread = sqrt.(diag(covariance))
    correlation = covariance ./ (spread * spread')
    # Number of estimated quantities: the parameters and, with estimated weights, one scale
    # factor per group that is above its floor.
    estimates = count + (estimated ? Base.count(>(1), scales) : 0)
    likelihood = estimated ? objective : n * log(objective / n)
    return CalibrationResult(set, values, [initial[p.name] for p in set], objective, initial_objective,
        deviations_at(problem, vcat([p.name => v for (p, v) in zip(set, values)], fixed)), intervals, at_bound, correlation, n,
        likelihood + 2 * estimates, likelihood + estimates * log(n), method, evaluations, converged,
        [first(g) => s for (g, s) in zip(groups, scales)], problem.weighting)
end

"""
    multistart(problem; candidates = 40, starts = 3, seed = 1, options...) -> NamedTuple

Calibration from several starting points, against local minima. `candidates` points are
drawn uniformly within the bounds, on the scale of each parameter, and simulated;
[`calibrate`](@ref) is then run from the values of the configuration and from the
`starts` best candidates. The simulations of the candidates and the calibrations run on
the available threads. Returns `best` (the result with the lowest
objective), `results` (all of them, the start of the configuration first),
`candidate_objectives` and `failed`, the number of starts from which the calibration
could not proceed (the simulations fail around them): these are set aside, and an error
is raised only if every start fails. Results that end on clearly different objectives
show local minima; `options` are passed to `calibrate`.
"""
function multistart(problem::AbstractCalibrationProblem; candidates::Integer = 40, starts::Integer = 3,
    seed::Integer = 1, quiet::Bool = false, options...)
    set = calibrated(problem)
    generator = Random.MersenneTwister(seed)
    lower = [transformed(p, p.lower) for p in set]
    upper = [transformed(p, p.upper) for p in set]
    points = [lower .+ rand(generator, length(set)) .* (upper .- lower) for _ in 1:candidates]
    objectives = fill(Inf, candidates)
    Threads.@threads for i in 1:candidates
        r = residual_vector(problem, set, points[i])
        r === nothing || (objectives[i] = first(concentrate(problem, r)))
    end
    method = get(options, :gradient, :auto)
    method === :auto && (method = gradient_method(problem; quiet))
    # The calibrations, from the values of the configuration and from the best
    # candidates, run on the available threads.
    chosen = sortperm(objectives)[1:min(starts, count(isfinite, objectives))]
    found = Vector{Union{Nothing,CalibrationResult}}(nothing, 1 + length(chosen))
    reasons = fill("", length(found))
    Threads.@threads for k in eachindex(found)
        # A start from which the calibration cannot proceed (the simulations fail around
        # it) is set aside: it does not stop the others.
        try
            if k == 1
                found[k] = calibrate(problem; options..., gradient = method, quiet)
            else
                i = chosen[k-1]
                start = [p.name => natural(p, points[i][j]) for (j, p) in enumerate(set)]
                quiet || @info "Calibration from another start (objective $(round(objectives[i]; sigdigits = 5)))"
                found[k] = calibrate(problem; options..., start, gradient = method, quiet)
            end
        catch error
            error isa InterruptException && rethrow()
            reasons[k] = sprint(showerror, error)
        end
    end
    results = collect(CalibrationResult, filter(!isnothing, found))
    isempty(results) && error("no start of the calibration succeeds: " * join(unique(reasons), "; "))
    failed = count(isnothing, found)
    failed == 0 || quiet || @warn "$failed of $(length(found)) starts of the calibration failed" reasons = filter(!isempty, reasons)
    return (best = results[argmin([r.objective for r in results])], results = results,
        candidate_objectives = objectives, failed = failed)
end

function Base.show(io::IO, ::MIME"text/plain", result::CalibrationResult)
    println(io, "CalibrationResult: objective ", round(result.objective; sigdigits = 5), " (start ",
        round(result.initial_objective; sigdigits = 5), "), ", result.points, " points, ",
        result.evaluations, " simulations, ", result.gradient, result.converged ? "" : ", not converged")
    for (i, p) in enumerate(result.parameters)
        low, high = result.intervals[i]
        println(io, "  ", rpad(p.name, 14), round(result.values[i]; sigdigits = 4), "  [",
            round(low; sigdigits = 3), ", ", round(high; sigdigits = 3), "]",
            result.at_bound[i] ? "  on a bound" : "")
    end
    for (name, d) in result.series
        println(io, "  ", rpad(name, 14), "rms ", round(d.rms; sigdigits = 3), ", weighted ",
            round(d.weighted; sigdigits = 4), " over ", d.count, " points")
    end
    result.weighting === :estimated && println(io, "  uncertainties multiplied by ",
        join(("$(round(s; sigdigits = 3)) ($name)" for (name, s) in result.scales), ", "))
    print(io, "  AIC ", round(result.aic; digits = 1), ", BIC ", round(result.bic; digits = 1))
end

"""
    likelihood_profile(problem, result, name; points = 9, within = nothing,
                       continuation = false, options...) -> NamedTuple

Likelihood profile of a calibrated parameter: the parameter is fixed at `points` values
across its bounds (or across the interval `within = (low, high)`, which must contain the
calibrated value) and the others are calibrated again each time. Returns the `values`,
the `objective` of each, the `estimates` (values of all the calibrated parameters at each
point, `name => value`), and the `interval` where the objective stays below its minimum
plus 3.84 (95 %, one degree of freedom) with estimated weights, or plus
`3.84 * objective_min / (n - p)` with the given uncertainties (variance of the residuals
estimated from the fit). An interval that reaches a bound means that the data
do not bound the parameter on that side: it is not identifiable there.

Without `continuation`, every point starts from the calibrated values and the points run
on the available threads. With `continuation`, the points are visited outwards from the
calibrated value, each starting from the estimates of the previous one, then back from
each end of the grid, and the best of the two passes is kept at each point: for a
problem whose calibrations depend on their start (a narrow valley, local minima). The
two sides run in parallel. `options` are passed to [`calibrate`](@ref).
"""
function likelihood_profile(problem::AbstractCalibrationProblem, result::CalibrationResult, name::AbstractString;
    points::Integer = 9, within = nothing, continuation::Bool = false, options...)
    position = findfirst(p -> p.name == name, result.parameters)
    position === nothing && throw(ArgumentError("\"$name\" is not a calibrated parameter"))
    p = result.parameters[position]
    low, high = within === nothing ? (p.lower, p.upper) : (Float64(within[1]), Float64(within[2]))
    p.lower <= low <= result.values[position] <= high <= p.upper || throw(ArgumentError(
        "the interval of the profile of \"$name\" must lie within its bounds and contain its calibrated value"))
    optimum = transformed(p, result.values[position])
    grid = sort!(unique!(vcat(collect(range(transformed(p, low), transformed(p, high); length = points)), optimum)))
    center = findfirst(u -> isapprox(u, optimum), grid)
    objective = fill(NaN, length(grid))
    estimates = [Pair{String,Float64}[] for _ in grid]
    objective[center] = result.objective
    estimates[center] = [q.name => v for (q, v) in zip(result.parameters, result.values)]
    # Calibration of the other parameters with the profiled one fixed at the point `i`.
    function fit(i, start)
        try
            inner = calibrate(problem; start, fixed = [name => natural(p, grid[i])], quiet = true,
                gradient = result.gradient, options...)
            return inner.objective, vcat([q.name => v for (q, v) in zip(inner.parameters, inner.values)],
                String(name) => natural(p, grid[i]))
        catch
            return NaN, Pair{String,Float64}[]
        end
    end
    if continuation
        @sync for side in (center+1:length(grid), center-1:-1:1)
            Threads.@spawn begin
                previous = estimates[center]
                for i in side                                   # outwards
                    objective[i], estimates[i] = fit(i, Dict(previous))
                    isfinite(objective[i]) && (previous = estimates[i])
                end
                for i in Iterators.drop(reverse(side), 1)       # back from the end
                    value, found = fit(i, Dict(previous))
                    if isfinite(value) && !(value >= objective[i])
                        objective[i], estimates[i] = value, found
                    end
                    isfinite(objective[i]) && (previous = estimates[i])
                end
            end
        end
    else
        Threads.@threads for i in setdiff(eachindex(grid), center)
            objective[i], estimates[i] = fit(i, Dict(estimates[center]))
        end
    end
    lowest = minimum(filter(isfinite, objective))
    threshold = result.weighting === :estimated ? lowest + 3.84 :
                lowest * (1 + 3.84 / max(result.points - length(result.parameters), 1))
    inside = [natural(p, u) for (u, value) in zip(grid, objective) if value <= threshold]
    return (name = String(name), values = natural.(Ref(p), grid), objective = objective,
        estimates = estimates, threshold = threshold, interval = (minimum(inside), maximum(inside)),
        bounded = (minimum(inside) > low * (1 + 1e-9), maximum(inside) < high * (1 - 1e-9)))
end

# Scalar outputs of a simulation for the sensitivity analysis: the weighted sum of
# squares of each series and their total. `x` is in the unit cube.
function sensitivity_outputs(problem::AbstractCalibrationProblem, parameters, x::AbstractVector)
    values = [p.name => natural(p, transformed(p, p.lower) + x[i] * (transformed(p, p.upper) - transformed(p, p.lower)))
              for (i, p) in enumerate(parameters)]
    parts = series_residuals(problem, values)
    parts === nothing && return fill(NaN, length(series_names(problem)) + 1)
    return vcat([sum(abs2, r) for r in parts], first(concentrate(problem, reduce(vcat, parts))))
end

# Weighted residuals of each observed series of a model, `nothing` when the simulation
# fails or when a state of the simulation cannot be observed (speciation that does not
# converge); names of the series; deviations of each series.
function series_residuals(problem::CalibrationProblem, values)
    return try
        simulation, observations = observed_simulation(problem, values)
        residuals(problem, simulation, observations)
    catch error
        error isa InterruptException && rethrow()
        nothing
    end
end
series_names(problem::CalibrationProblem) = [o.name for o in problem.observations]
deviations_at(problem::CalibrationProblem, values) = series_deviations(problem, observed_simulation(problem, values)...)

function evaluate_points(f, points)
    results = Vector{Vector{Float64}}(undef, length(points))
    Threads.@threads for i in eachindex(points)
        results[i] = collect(Float64, f(points[i]))
    end
    return results
end

sensitivity_function(problem::AbstractCalibrationProblem) = x -> sensitivity_outputs(problem, problem.parameters, x)
output_names(problem::AbstractCalibrationProblem) = vcat(series_names(problem), "total")

"""
    morris(problem; trajectories = 10, levels = 4, seed = 1) -> NamedTuple
    morris(f, k; names, outputs, trajectories = 10, levels = 4, seed = 1)

Elementary effects of Morris (1991, doi 10.1080/00401706.1991.10484804) for every
parameter of the problem (calibrated or not),
varied across its bounds on its scale. The outputs are the weighted sum of squares of
each observed series and the objective of the calibration without the priors
(`total`). Returns `names`, `outputs`, and the matrices
`mu_star` (mean of the absolute effects: influence) and `sigma` (their standard
deviation: non-linearity and interactions), parameters in rows and outputs in columns.
The simulations run on the available threads.

The second form applies to any function `f` of a point of the unit cube of dimension
`k` that returns a vector of outputs.
"""
morris(problem::AbstractCalibrationProblem; options...) = morris(sensitivity_function(problem),
    length(problem.parameters); names = [p.name for p in problem.parameters],
    outputs = output_names(problem), options...)

function morris(f, k::Integer; names = string.(1:k), outputs = nothing, trajectories::Integer = 10,
    levels::Integer = 4, seed::Integer = 1)
    generator = Random.MersenneTwister(seed)
    delta = levels / (2 * (levels - 1))
    points, moves = Vector{Float64}[], Tuple{Int,Int,Int,Float64}[]
    for _ in 1:trajectories
        x = [rand(generator, 0:(levels÷2-1)) / (levels - 1) for _ in 1:k]
        push!(points, copy(x))
        for j in Random.randperm(generator, k)
            previous = length(points)
            x[j] += delta
            push!(points, copy(x))
            push!(moves, (j, previous, length(points), delta))
        end
    end
    results = evaluate_points(f, points)
    outputs = outputs === nothing ? string.(eachindex(first(results))) : outputs
    effects = [Float64[] for _ in 1:k, _ in outputs]
    for (j, from, to, step) in moves, q in eachindex(outputs)
        effect = (results[to][q] - results[from][q]) / step
        isfinite(effect) && push!(effects[j, q], effect)
    end
    mean_abs(v) = isempty(v) ? NaN : sum(abs, v) / length(v)
    deviation_of(v) = length(v) < 2 ? NaN : sqrt(sum(abs2, v .- sum(v) / length(v)) / (length(v) - 1))
    return (names = collect(String, names), outputs = collect(String, outputs), mu_star = mean_abs.(effects),
        sigma = deviation_of.(effects), simulations = length(points),
        failed = count(r -> any(isnan, r), results))
end

"""
    sobol(problem; samples = 256, bootstrap = 200, seed = 1) -> NamedTuple
    sobol(f, k; names, outputs, samples = 256, bootstrap = 200, seed = 1)

Variance-based sensitivity indices of Sobol (2001, doi 10.1016/S0378-4754(00)00270-6) for
every parameter of the problem, with the estimators of Saltelli et al. (2010,
doi 10.1016/j.cpc.2009.09.018) for the first-order index and of Jansen (1999,
doi 10.1016/S0010-4655(98)00154-4) for the total index, on `samples * (k + 2)` simulations. Returns `first_order` and `total`
(parameters in rows, outputs in columns: each observed series, then their total) and
their 95 % confidence intervals by bootstrap, `first_order_interval` and
`total_interval`. The simulations run on the available threads.

The second form applies to any function `f` of a point of the unit cube of dimension
`k` that returns a vector of outputs.
"""
sobol(problem::AbstractCalibrationProblem; options...) = sobol(sensitivity_function(problem),
    length(problem.parameters); names = [p.name for p in problem.parameters],
    outputs = output_names(problem), options...)

function sobol(f, k::Integer; names = string.(1:k), outputs = nothing, samples::Integer = 256,
    bootstrap::Integer = 200, seed::Integer = 1)
    generator = Random.MersenneTwister(seed)
    a = [rand(generator, k) for _ in 1:samples]
    b = [rand(generator, k) for _ in 1:samples]
    mixed = [[(x = copy(a[n]); x[j] = b[n][j]; x) for n in 1:samples] for j in 1:k]
    results = evaluate_points(f, vcat(a, b, reduce(vcat, mixed)))
    outputs = outputs === nothing ? string.(eachindex(first(results))) : outputs
    block(i) = results[(i-1)*samples+1:i*samples]
    fa, fb, fab = block(1), block(2), [block(2 + j) for j in 1:k]
    valid = [n for n in 1:samples if all(isfinite, fa[n]) && all(isfinite, fb[n]) &&
                                     all(j -> all(isfinite, fab[j][n]), 1:k)]
    indices(rows, j, q) = begin
        ya, yb, yab = [fa[n][q] for n in rows], [fb[n][q] for n in rows], [fab[j][n][q] for n in rows]
        everything = vcat(ya, yb)
        variance = sum(abs2, everything .- sum(everything) / length(everything)) / (length(everything) - 1)
        (sum(yb .* (yab .- ya)) / length(rows) / variance, sum(abs2, ya .- yab) / (2 * length(rows)) / variance)
    end
    first_order, total = zeros(k, length(outputs)), zeros(k, length(outputs))
    first_interval = Matrix{Tuple{Float64,Float64}}(undef, k, length(outputs))
    total_interval = similar(first_interval)
    quantile_of(v, level) = sort(v)[clamp(round(Int, level * length(v)), 1, length(v))]
    for j in 1:k, q in eachindex(outputs)
        first_order[j, q], total[j, q] = indices(valid, j, q)
        draws = [indices(rand(generator, valid, length(valid)), j, q) for _ in 1:bootstrap]
        first_interval[j, q] = (quantile_of(first.(draws), 0.025), quantile_of(first.(draws), 0.975))
        total_interval[j, q] = (quantile_of(last.(draws), 0.025), quantile_of(last.(draws), 0.975))
    end
    return (names = collect(String, names), outputs = collect(String, outputs), first_order = first_order,
        total = total, first_order_interval = first_interval, total_interval = total_interval,
        simulations = length(results), failed = samples - length(valid))
end
