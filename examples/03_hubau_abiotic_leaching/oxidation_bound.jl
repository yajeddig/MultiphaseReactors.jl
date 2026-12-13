# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 3: smallest amount of ferrous iron that was oxidised in the test in acidified
# water, from the measurements alone (dissolved iron and redox potential), without any
# hypothesis on the minerals, compared with what the uncatalysed oxidation by oxygen gives.
#
#     julia --project=. examples/03_hubau_abiotic_leaching/oxidation_bound.jl
#
# Ferrous iron does not precipitate at pH 1.7. Whatever the solids release or consume,
#     oxidised >= Fe(II) at the start - Fe(II) at the end - Fe(II) withdrawn by sampling,
# since every source of ferrous iron (dissolution, reduction of ferric iron by sulfides)
# adds to the left-hand side. Two bounds:
# - without the potential: Fe(II) at the end <= dissolved iron at the end;
# - with the potential: Fe(II) = Fe / (1 + R), the ferric to ferrous ratio R following the
#   Nernst slope from the first point, where R is known (the ferric iron added over the
#   soluble iron of the ore, taken as ferrous). The formal potential is taken as constant;
#   the bounds are also given for a formal potential that drifts by + or - `DRIFT` mV after
#   the first point.
# Sampling: the volumes are not published. HYPOTHESIS: `SAMPLE` mL of liquid withdrawn at
# each measured point, the evaporation being compensated with water (as the article says).

using MultiphaseReactors
using Printf

const HERE = @__DIR__
const SAMPLE = 5.0                       # mL per measured point (hypothesis)
const FACTORS = (1.0, 8.5, 20.0)         # acidity factor: none, prior of the example, upper bound
const PERIODS = ((0.0, 7.5), (7.5, 16.5), (16.5, 24.0))
const DRIFT = 10.0                       # mV, drift of the formal potential after the first point

config = load_config(joinpath(HERE, "config.yaml"))
water = Float64(config.raw["solution"]["water_mass"])                      # kg
added = 2 * Float64(config.raw["solution"]["recipe"]["Fe2(SO4)3"]) * water   # mol of Fe(III) added
observations = Dict(o.name => o.series for o in load_observations(config))
iron, potential = observations["Fe"], observations["Eh"]
# Law of Wermink and Versteeg (2017) without acidity factor: k [Fe(II)]^2, kg/mol/day.
constant = 0.325235

function interpolate(series, t)
    times, values = series.times, series.values
    t <= first(times) && return first(values)
    t >= last(times) && return last(values)
    i = searchsortedlast(times, t)
    return values[i] + (values[i+1] - values[i]) * (t - times[i]) / (times[i+1] - times[i])
end
dissolved(t) = interpolate(iron, t) / 55847 * water                       # mol (1 L taken as 1 kg)
slope = 1e3 * log(10) * 8.314462 * config.temperature / 96485.33          # mV per decade
first_ratio = added / (dissolved(0.0) - added)
formal = interpolate(potential, 0.0) - slope * log10(first_ratio)
# `drift` shifts the formal potential after the first point, where the ratio is known.
ratio(t; drift = 0.0) = 10^((interpolate(potential, t) - formal - (t > first(potential.times) ? drift : 0.0)) / slope)
ferrous(t; drift = 0.0) = dissolved(t) / (1 + ratio(t; drift))
integral(f, a, b; n = 2000) = sum(f(a + (i - 0.5) * (b - a) / n) for i in 1:n) * (b - a) / n
# Uncatalysed oxidation between two days for a ferrous iron given in mol, in mol.
uncatalysed(f, a, b) = constant * integral(t -> (f(t) / water)^2, a, b) * water

last_day = last(iron.times)
withdrawn(volume) = sum(iron.values) / 55847 * volume / 1000
@printf("Dissolved iron: %.1f mmol at the first point, %.1f at most (day %.1f), %.1f at day %.1f\n",
    1e3 * dissolved(0.0), 1e3 * maximum(iron.values) / 55847 * water, iron.times[argmax(iron.values)],
    1e3 * dissolved(last_day), last_day)
@printf("Ferric iron added at the start: %.2f mmol; ratio at the first point %.3f, formal potential %.0f mV\n",
    1e3 * added, first_ratio, formal)
println("\nWithout the potential: Fe(II) oxidised >= Fe(II) at the start - dissolved iron at the end - sampling")
for volume in (0.0, SAMPLE, 2 * SAMPLE)
    @printf("  %4.0f mL per sample: %.1f mmol withdrawn, at least %.1f mmol oxidised\n", volume,
        1e3 * withdrawn(volume), 1e3 * (dissolved(0.0) - added - dissolved(last_day) - withdrawn(volume)))
end
println("  Uncatalysed oxidation by oxygen over the test if all the dissolved iron were ferrous (upper bound):")
for factor in FACTORS
    @printf("    acidity factor %4.1f: %.1f mmol\n", factor, 1e3 * factor * uncatalysed(dissolved, 0.0, last_day))
end
println("\nWith the potential: Fe(II) = Fe / (1 + R)")
@printf("  %-14s %10s %10s %14s %s\n", "days", "Fe(II) in", "Fe(II) out", "oxidised >=", "uncatalysed, factors " * join(FACTORS, ", "))
for (a, b) in PERIODS
    b = min(b, last_day)
    @printf("  %4.1f to %4.1f   %8.1f   %8.1f   %10.1f     %s   (mmol)\n", a, b, 1e3 * ferrous(a), 1e3 * ferrous(b),
        1e3 * (ferrous(a) - ferrous(b)), join((@sprintf("%.1f", 1e3 * f * uncatalysed(ferrous, a, b)) for f in FACTORS), ", "))
end
total = ferrous(0.0) - ferrous(last_day) - withdrawn(SAMPLE)
@printf("  Whole test: at least %.1f mmol oxidised (%.1f mmol withdrawn); uncatalysed %s mmol\n", 1e3 * total,
    1e3 * withdrawn(SAMPLE), join((@sprintf("%.1f", 1e3 * f * uncatalysed(ferrous, 0.0, last_day)) for f in FACTORS), ", "))
a, b = PERIODS[2]
@printf("  Days %.1f to %.1f: at least %.1f mg/L/h on average\n", a, b,
    (ferrous(a) - ferrous(b)) * 55847 / water / ((b - a) * 24))
println("\nSensitivity to a drift of the formal potential after the first point")
for drift in (-DRIFT, DRIFT)
    f(t) = ferrous(t; drift)
    @printf("  %+3.0f mV: whole test at least %.1f mmol (uncatalysed %s); days %.1f to %.1f at least %.1f mmol, %.1f mg/L/h (uncatalysed %s)\n",
        drift, 1e3 * (ferrous(0.0) - f(last_day) - withdrawn(SAMPLE)),
        join((@sprintf("%.1f", 1e3 * x * uncatalysed(f, 0.0, last_day)) for x in FACTORS), ", "), a, b,
        1e3 * (f(a) - f(b)), (f(a) - f(b)) * 55847 / water / ((b - a) * 24),
        join((@sprintf("%.1f", 1e3 * x * uncatalysed(f, a, b)) for x in FACTORS), ", "))
end
