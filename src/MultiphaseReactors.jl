# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    MultiphaseReactors

Dynamic simulation of reactive multiphase stirred reactors: aqueous speciation at
equilibrium, kinetic dissolution and precipitation of solids, solid solutions.

The chemistry is never hard-coded: species and reactions come from a thermodynamic
database and from YAML configuration files.
"""
module MultiphaseReactors

using EzXML: EzXML, eachelement, nodecontent, nodename, readxml
using ForwardDiff: ForwardDiff
using LinearAlgebra
using Logging: Logging
using Random: Random
using OrdinaryDiffEqBDF: FBDF
using OrdinaryDiffEqRosenbrock: Rodas5P
using SciMLBase: SciMLBase, CallbackSet, ContinuousCallback, DiscreteCallback, NoInit,
    ODEFunction, ODEProblem, solve, successful_retcode

# Tell the integrator whether an event changed the state. The function was renamed
# between two major versions of SciMLBase, both of which are supported.
const mark_modified! = isdefined(SciMLBase, :derivative_discontinuity!) ?
                       SciMLBase.derivative_discontinuity! : SciMLBase.u_modified!
using YAML: YAML

export SpeciesClass, PRIMARY, REDOX, COMPLEX, MINERAL, GAS
export LogKPolynomial, LogKPoint, LogKTable, LogK, logk
export DebyeHuckelTable, debye_huckel
export DatabaseSpecies, SpeciesTable, ThermoDatabase
export load_thermoddem, default_database_path
export expand_reaction, rewrite_reaction
export select_aqueous, select_minerals, select_gases, atomic_masses
export Species, ChemicalSystem, species_names, aqueous_species
export LogKOverride, override_logk, apply_overrides, add_species, reaction_constant, parse_equation
export element_matrix, charges, balance_residuals, check_balances, change_basis
export ActivityModel, Ideal, Davies, Bdot, ln_gamma!, activity_model, ionic_strength, max_ionic_strength
export SpeciationEquations, speciation_residual, balance_scale
export SpeciationEngine, NativeEngine, SpeciationProblem, AqueousState, speciate
export molality, activity, activity_coefficient, water_activity, pH, charge_imbalance
export saturation_indices, saturation_index, log_fugacities, proton_index
export RedoxCouple, standard_potential, pe, Eh
export parse_formula, formula_components, total_charge, SolutionRecipe, solution_recipe
export components_from_elements
export SurfaceModel, NoSurface, ConstantSurface, MonoSize, SizeDistribution, RoughSurface
export relative_volume, relative_area, max_thickness
export RateLaw, RateContext, rate, arrhenius, ConstantRate, MassActionRate, NominalMassActionRate
export ProportionalControlRate, proportional_control, ValidityDomain, law_domains
export GenericRate, register_rate_law
export ElectrochemicalRate, NominalRatioRate, TransitionStateRate, PrecipitationRate, fast_equilibrium
export PrecipitationLaw, NucleationGrowthRate, crystal_count, nuclei_fraction
export MonodPirt, BiomassProfile, BioOxidationRate, BiomassGrowthRate, specific_growth_rate
export biomass_solid, biological_oxidation, gas_solubility
export SolidPhase, mineral_solid, formula_solid, mineral_constants
export MixingModel, IdealMixing, ln_activity_coefficient, smoothed_composition
export KineticReaction, StoichiometryTerm, dissolution, precipitation, aqueous_reaction, SolidSolution
export Feed, cumulative_feed, Outflow, ReactorEvent, Addition, Withdrawal, Controller
export ReactorModel, reactor_rhs!, make_consistent!
export Simulation, EventRecord, simulate, aqueous_state, solid_amount, solid_amounts, extent, IntegrationFailure
export phase_amount, phase_composition, total_saturation
export SolidConfig, ModelConfig, load_config, initial_state, logk_discrepancies
export ObservationOperator, observe, TotalConcentration, NernstPotential, NominalPotential
export YuePotential, ReagentAdded, SolidConversion, SolidAmount
export CrystallisedFraction, InductionTime, equilibrium_amount
export ObservationSeries, load_series, observations_path, deviation, Observation, load_observations
export CalibrationParameter, CalibrationProblem, CalibrationResult, calibrate, multistart, residuals
export with_values, build_config, gradient_method, series_deviations, likelihood_profile, morris, sobol
export calibration_objective, ImposedConcentration, imposed_domains
export AbstractCalibrationProblem, Trial, JointProblem, load_campaign
export BiomassAmount, Log10Of
export MineralReconciliation, reconcile_mineralogy
export BiomassSolidRate

include("database/interpolation.jl")
include("database/logk.jl")
include("database/types.jl")
include("database/thermoddem.jl")
include("database/selection.jl")
include("chemistry/system.jl")
include("chemistry/balance.jl")
include("chemistry/basis.jl")
include("chemistry/override.jl")
include("activity/models.jl")
include("speciation/problem.jl")
include("speciation/residual.jl")
include("speciation/native.jl")
include("speciation/properties.jl")
include("speciation/redox.jl")
include("speciation/initialization.jl")
include("solids/surface.jl")
include("solids/mixing.jl")
include("kinetics/laws.jl")
include("kinetics/biology.jl")
include("reactor/model.jl")
include("solve/simulate.jl")
include("io/config.jl")
include("io/reactor.jl")
include("observe/operators.jl")
include("calibrate/calibration.jl")
include("calibrate/joint.jl")
include("solids/reconciliation.jl")

end # module
