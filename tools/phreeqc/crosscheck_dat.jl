# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Compare the log K of a PHREEQC database file with those of the Thermoddem XML export,
# for all the species of the chemical systems used in the verification tests.
#
# Usage:
#     julia --project=. tools/phreeqc/crosscheck_dat.jl [PHREEQC_DAT] [THRESHOLD]
#
# Prints a Markdown report: one summary line per system, then the species whose
# deviation exceeds THRESHOLD (default 0.001 log unit) at one temperature at least.

using MultiphaseReactors
using Printf

const TEMPERATURES_CELSIUS = (25.0, 42.0, 60.0)
const GAS_CONSTANT = 8.31446261815324      # J/mol/K
const REFERENCE_TEMPERATURE = 298.15       # K

const SYSTEMS = [
    "Sulfuric acid" => ["H2O", "H+", "SO4-2"],
    "Carbonates" => ["H2O", "H+", "HCO3-", "Na+", "Ca+2"],
    "Fe-SO4" => ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+", "NH3", "Ca+2"],
]

# One entry of the PHREEQC file: log K at 25 degC, enthalpy (kJ/mol) and polynomial.
mutable struct DatEntry
    log_k::Float64
    delta_h::Float64
    analytic::Vector{Float64}
end

DatEntry() = DatEntry(NaN, NaN, Float64[])

function evaluate(entry::DatEntry, T::Float64)
    if length(entry.analytic) >= 5
        a = entry.analytic
        return a[1] + a[2] * T + a[3] / T + a[4] * log10(T) + a[5] / T^2
    elseif !isnan(entry.delta_h)
        # Van 't Hoff equation, as PHREEQC does without -analytic.
        return entry.log_k - entry.delta_h * 1000 / (GAS_CONSTANT * log(10)) *
                             (1 / T - 1 / REFERENCE_TEMPERATURE)
    end
    return entry.log_k
end

# Read the SOLUTION_SPECIES and PHASES blocks: name => DatEntry.
function read_dat(path::AbstractString)
    aqueous = Dict{String,DatEntry}()
    phases = Dict{String,DatEntry}()
    block = :none
    current = nothing
    pending_phase = ""
    for raw in eachline(path)
        line = replace(raw, '﻿' => "", '\r' => "")
        text = strip(first(split(line, '#')))
        isempty(text) && continue
        if text in ("SOLUTION_SPECIES", "PHASES")
            block = Symbol(text)
            current = nothing
            continue
        elseif block != :none && occursin(r"^[A-Z_]+$", text) && !startswith(line, ' ') &&
               text in ("END", "SOLUTION_MASTER_SPECIES", "NAMED_EXPRESSIONS",
                   "EXCHANGE_SPECIES", "SURFACE_SPECIES", "RATES")
            block = :none
            continue
        end
        block == :none && continue
        indented = startswith(line, ' ') || startswith(line, '\t')
        if !indented
            if block == :SOLUTION_SPECIES
                product = first(split(strip(last(split(text, "=")))))
                current = get!(aqueous, product, DatEntry())
            elseif occursin(" = ", text)
                current = get!(phases, pending_phase, DatEntry())
            else
                pending_phase = text
                current = nothing
            end
        elseif current !== nothing
            fields = split(text)
            keyword = lowercase(fields[1])
            if keyword == "log_k"
                current.log_k = parse(Float64, fields[2])
            elseif keyword == "delta_h"
                current.delta_h = parse(Float64, fields[2])
            elseif keyword in ("-analytic", "-analytical_expression", "-a_e")
                current.analytic = parse.(Float64, fields[2:end])
            end
        end
    end
    return aqueous, phases
end

function main(args)
    dat_path = length(args) >= 1 ? args[1] : joinpath(pkgdir(MultiphaseReactors), "data",
        "thermoddem", "phreeqc", "ThermoddemV1.10_SansRedoxN.dat")
    threshold = length(args) >= 2 ? parse(Float64, args[2]) : 1e-3
    db = load_thermoddem()
    dat_aqueous, dat_phases = read_dat(dat_path)
    temperatures = TEMPERATURES_CELSIUS .+ 273.15

    println("# Cross-check of log K: PHREEQC file against XML export\n")
    println("- PHREEQC file: `", basename(dat_path), "`")
    println("- XML export: `", basename(db.path), "` (", db.origin, " ", db.version, ")")
    println("- Deviation = log K (PHREEQC file) - log K (XML polynomial), in the convention")
    println("  of the PHREEQC file (formation of aqueous species, dissolution of phases).\n")

    summary = String[]
    details = String[]
    for (title, components) in SYSTEMS
        system = ChemicalSystem(db, components; minerals = :all, gases = :all)
        # (name, kind, database species, sign of the file convention, file entry)
        rows = Tuple{String,String,DatabaseSpecies,Int,Union{Nothing,DatEntry}}[]
        for s in system.secondary
            push!(rows, (s.name, "aqueous", db.aqueous[s.name], -1, get(dat_aqueous, s.name, nothing)))
        end
        for s in system.minerals
            push!(rows, (s.name, "mineral", db.minerals[s.name], 1, get(dat_phases, s.name, nothing)))
        end
        for s in system.gases
            push!(rows, (s.name, "gas", db.gases[s.name], 1, get(dat_phases, s.name, nothing)))
        end
        compared = 0
        missing_names = String[]
        worst = zeros(length(temperatures))
        above = 0
        for (name, kind, species, sign, entry) in rows
            if entry === nothing
                push!(missing_names, "$name ($kind)")
                continue
            end
            compared += 1
            deviations = [evaluate(entry, T) - sign * logk(species.logk, T) for T in temperatures]
            worst .= max.(worst, abs.(deviations))
            if maximum(abs, deviations) > threshold
                above += 1
                push!(details, @sprintf("| %s | %s | %s | %.3f | %+.4f | %+.4f | %+.4f |",
                    title, name, kind, sign * logk(species.logk, temperatures[1]), deviations...))
            end
        end
        push!(summary, @sprintf("| %s | %d | %d | %d | %.1e | %.1e | %.1e | %s |", title,
            length(rows), compared, above, worst...,
            isempty(missing_names) ? "none" : join(missing_names, ", ")))
    end

    println("## Summary\n")
    println("| System | Species | Compared | Above ", threshold, " | Max 25 degC | Max 42 degC | Max 60 degC | Absent from the PHREEQC file |")
    println("|---|---|---|---|---|---|---|---|")
    foreach(println, summary)
    println("\n## Species above the threshold\n")
    if isempty(details)
        println("None.")
    else
        println("| System | Species | Kind | log K XML 25 degC | Dev. 25 degC | Dev. 42 degC | Dev. 60 degC |")
        println("|---|---|---|---|---|---|---|")
        foreach(println, details)
    end
end

main(ARGS)
