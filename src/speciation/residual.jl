# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Equations of the equilibrium speciation, in the extended form: the unknowns are the
# logarithms of the molalities of all the solutes. This file is the only place where
# these equations are written. The speciation solver and the reactor model both call
# `speciation_residual`, so that another form (unknowns reduced to the components) can
# be added here without touching them.

"""
    SpeciationEquations

Data of the speciation equations of a [`ChemicalSystem`](@ref) at one temperature, for a
given set of present species.

- `model`, `temperature`: activity model and temperature (kelvin).
- `stoichiometry`: all aqueous species (rows) against components (columns).
- `charges`: charge of each aqueous species.
- `ln_k`: natural logarithm of the constant of each secondary species.
- `solutes`: aqueous indices of the solutes that are present, in the order of the
  unknowns (components first, then secondary species).
- `balanced`: components that have a mass balance (present, other than the solvent).
- `secondary`: secondary species that are present (index among secondary species).
- `solvent`: index of the solvent among the components.
- `water_molar_mass`: kg/mol.

The residual has `length(secondary) + length(balanced) + 1` entries: mass action laws,
mass balances of the components, balance of the solvent.
"""
struct SpeciationEquations{M<:ActivityModel}
    model::M
    temperature::Float64
    stoichiometry::Matrix{Float64}
    charges::Vector{Float64}
    ln_k::Vector{Float64}
    solutes::Vector{Int}
    balanced::Vector{Int}
    secondary::Vector{Int}
    solvent::Int
    water_molar_mass::Float64
end

"""
    SpeciationEquations(system, model, temperature, present; logk_source = :polynomial)

Equations for the components flagged in `present` (one Boolean per component; the
solvent is always present). A secondary species is present when all the components it
holds are.
"""
function SpeciationEquations(system::ChemicalSystem, model::ActivityModel,
    temperature::Real, present::AbstractVector{Bool}; logk_source::Symbol = :polynomial)
    nc = length(system.components)
    nu = system.nu_secondary
    solvent = system.solvent
    solvent == 0 && throw(ArgumentError(
        "the chemical system has no solvent: build it with the `solvent` keyword"))
    secondary = [i for i in axes(nu, 1) if all(present[c] || nu[i, c] == 0 for c in 1:nc)]
    balanced = [c for c in 1:nc if present[c] && c != solvent]
    ln_k = log(10) .* [logk(k, temperature; source = logk_source)
                       for k in system.logk_secondary]
    return SpeciationEquations(model, Float64(temperature),
        [Matrix{Float64}(I, nc, nc); nu], charges(aqueous_species(system)), ln_k,
        [balanced; nc .+ secondary], balanced, secondary, solvent,
        system.components[solvent].molar_mass / 1000)
end

equation_count(eq::SpeciationEquations) = length(eq.secondary) + length(eq.balanced) + 1

# Molalities and log-activities of all aqueous species from the log-molalities of the
# present solutes.
function solution_state(eq::SpeciationEquations, ln_m::AbstractVector{S},
    masked::Union{Nothing,AbstractVector{Bool}} = nothing) where {S}
    na = size(eq.stoichiometry, 1)
    m = zeros(S, na)
    for (j, a) in enumerate(eq.solutes)
        m[a] = exp(ln_m[j])
    end
    ln_gamma = zeros(S, na)
    # Masked species (frozen components) do not contribute to the activity model.
    visible = masked === nothing ? m : [masked[a] ? zero(S) : m[a] for a in 1:na]
    ln_aw = ln_gamma!(ln_gamma, eq.model, visible, eq.charges, eq.temperature)
    ln_a = fill(S(-Inf), na)
    for (j, a) in enumerate(eq.solutes)
        ln_a[a] = ln_m[j] + ln_gamma[a]
    end
    ln_a[eq.solvent] = ln_aw
    return m, ln_a
end

# Moles of solvent per kg of solvent held by the solution: free water plus the water
# bound in (or released by) the secondary species.
function solvent_per_kg(eq::SpeciationEquations, m::AbstractVector)
    nc = size(eq.stoichiometry, 2)
    amount = 1 / eq.water_molar_mass + zero(eltype(m))
    for i in eq.secondary
        amount += eq.stoichiometry[nc+i, eq.solvent] * m[nc+i]
    end
    return amount
end

"""
    speciation_residual(eq, ln_m, water_mass, totals, scale; masked = nothing,
                        held = nothing) -> Vector

Residual of the speciation equations.

- `ln_m`: natural logarithm of the molality of each present solute (order of
  `eq.solutes`).
- `water_mass`: kg of solvent.
- `totals`: mol of each component of the system, solvent included.
- `scale`: one positive number per balanced component, then one for the solvent; each
  mass balance is divided by its scale.

Entries: mass action law of each present secondary species,
`ln a_i - sum_k nu[i,k] ln a_k + ln K_i`; mass balance of each balanced component,
`(W * sum_a nu[a,k] m_a - b_k) / scale_k`; balance of the solvent.

`masked` flags aqueous species that are frozen (see the reactor model): they are left
out of the activity model, and their equation is replaced by `ln m = held`, `held`
giving the frozen value of each solute.

All arguments accept any real number type (automatic differentiation).
"""
function speciation_residual(eq::SpeciationEquations, ln_m::AbstractVector,
    water_mass::Real, totals::AbstractVector, scale::AbstractVector{<:Real};
    masked::Union{Nothing,AbstractVector{Bool}} = nothing,
    held::Union{Nothing,AbstractVector{<:Real}} = nothing)
    S = promote_type(eltype(ln_m), typeof(water_mass), eltype(totals))
    nc = size(eq.stoichiometry, 2)
    m, ln_a = solution_state(eq, ln_m, masked)
    out = zeros(S, equation_count(eq))
    row = 0
    offset = length(eq.balanced)
    for (r, i) in enumerate(eq.secondary)
        if masked !== nothing && masked[nc+i]
            out[row+=1] = ln_m[offset+r] - held[offset+r]
            continue
        end
        value = ln_a[nc+i] + eq.ln_k[i]
        for c in 1:nc
            nu = eq.stoichiometry[nc+i, c]
            nu == 0 || (value -= nu * ln_a[c])
        end
        out[row+=1] = value
    end
    for (n, c) in enumerate(eq.balanced)
        if masked !== nothing && masked[c]
            out[row+=1] = ln_m[n] - held[n]
            continue
        end
        total = zero(eltype(m))
        for a in eq.solutes
            total += eq.stoichiometry[a, c] * m[a]
        end
        out[row+=1] = (water_mass * total - totals[c]) / scale[n]
    end
    out[row+=1] = (water_mass * solvent_per_kg(eq, m) - totals[eq.solvent]) / scale[end]
    return out
end

"""
    balance_scale(eq, ln_m, water_mass, totals) -> Vector{Float64}

Scale of each mass balance of [`speciation_residual`](@ref): the sum of the absolute
contributions to the total of each balanced component, then the total of the solvent.
"""
function balance_scale(eq::SpeciationEquations, ln_m::AbstractVector{<:Real},
    water_mass::Real, totals::AbstractVector{<:Real})
    scale = zeros(length(eq.balanced) + 1)
    for (n, c) in enumerate(eq.balanced)
        for (j, a) in enumerate(eq.solutes)
            scale[n] += abs(eq.stoichiometry[a, c]) * exp(ln_m[j])
        end
        scale[n] = water_mass * scale[n] + abs(totals[c])
    end
    scale[end] = max(abs(totals[eq.solvent]), water_mass / eq.water_molar_mass)
    return scale
end
