# MMIEF: spherically symmetric, massless Einstein–Klein–Gordon (EKG) evolution
# in minimally modified ingoing Eddington–Finkelstein (MMIEF) coordinates,
# after Marsa & Choptuik, Phys. Rev. D 54, 4929 (1996), generalised to
# spacetime dimension D. The default and target is D = 6, i.e. (5+1);
# D = 4 reproduces the original (3+1) implementation.
#
# Metric and gauge (see EQUATIONS.md):
#   ds² = -α² dt² + a² (dr + β dt)² + J² dΩ²_(D-2),   J = r + f(t),   α = a(1-β).
#   r is the fixed numerical grid coordinate; J is the areal radius.
#   A = K^r_r, B = K^θ_θ with K_ij = -½ L_n γ_ij;  G_D = c = 1, κ_D = 8π.
#   Scalar: Φ = ∂_r φ,  Π = (a/α)(∂_t φ - β Φ).
#
# Two solver paths share the physics modules below:
#   run_evolution          baseline ("partially constrained"): a and B are
#                          evolved; a is re-projected onto the Hamiltonian
#                          constraint at every RK4 stage.
#   run_constraint_solved  a is reconstructed from the Hamiltonian constraint
#                          at every stage and never evolved; B is evolved
#                          (see CONSTRAINED_FORMULATION.md).
# In both, A comes from the momentum constraint and f from horizon locking.
# Research prototype: not convergence-validated (see VALIDATION.md).
module MMIEF
# Include every submodule once, at package load time (Julia 1.12 world-age safe).
# Order matters: a module may only `using ..X` modules included before it.
include("Types.jl")              # Config, state column indices
include("Grid.jl")               # fixed radial grid r_i, config validation
include("FiniteDifferences.jl")  # 4th-order d/dr, Kreiss–Oliger filter
include("Geometry.jl")           # gauge (α, β), Tangherlini data, horizon locking
include("ScalarField.jl")        # pulse profile, Klein–Gordon RHS
include("EinsteinEquations.jl")  # evolution equations for a and B
include("Constraints.jl")        # momentum (A) and Hamiltonian (a) constraint solves
include("InitialData.jl")        # constraint-satisfying initial slice
include("BoundaryConditions.jl") # approximate outgoing conditions at r_max
include("Integrators.jl")        # generic RK4 with projection hooks
include("MethodOfLines.jl")      # PDE-agnostic MoL step and CFL step size
include("Observers.jl")          # sampling φ at fixed areal radius J_obs
include("Diagnostics.jl")        # masses and constraint residuals
include("DataOutput.jl")         # RunData, versioned CSV/TOML output
include("Evolution.jl")          # baseline solver path
include("Analysis.jl")           # exploratory QNM fit and local power index
include("ConstraintSolvedEvolution.jl")  # constraint-solved solver path

using .Types: Config, SimulationState, KAPPA, sphere_dim, unit_sphere_area, mass_from_mu, mu_from_mass
using .Grid: radial_grid, RadialGrid
using .Geometry: schwarzschild_fields, mmief_outgoing_delay, tangherlini_mu, misner_sharp_mu, misner_sharp_mass
using .InitialData: initial_data
using .Diagnostics: diagnostics
using .DataOutput: RunData, save_run, load_run, save_csv, save_waveforms, waveform_filename
using .Evolution: run_evolution, vacuum_test
using .Analysis: fit_qnm, local_power_index, local_loglog_slope, fit_tail_model, fit_qnm_tail,
       scalar_l0_qnm_reference, scalar_tail_exponent
using .ConstraintSolvedEvolution: run_constraint_solved, vacuum_constrained_rhs

export Config, SimulationState, RadialGrid, radial_grid, schwarzschild_fields,
       KAPPA, sphere_dim, unit_sphere_area, mass_from_mu, mu_from_mass,
       tangherlini_mu, misner_sharp_mu, misner_sharp_mass,
       initial_data, diagnostics, run_evolution, vacuum_test, RunData,
       save_run, load_run, save_csv, save_waveforms, waveform_filename,
       fit_qnm, local_power_index, local_loglog_slope, fit_tail_model,
       fit_qnm_tail, mmief_outgoing_delay, scalar_l0_qnm_reference, scalar_tail_exponent,
       run_constraint_solved, vacuum_constrained_rhs
end # module MMIEF
