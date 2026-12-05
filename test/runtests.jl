using Test
using MMIEF
# The original (3+1) test-suite runs unchanged at D = 4 with the former (3+1)
# defaults (M0 = 1, i.e. rh = 2); D = 6 tests are in test_five_plus_one.jl.
config3p1(; kw...) = MMIEF.Config(; D=4, rh=2.0, rmax=600.0, dr=0.25, tmax=400.0,
    pulse_r0=20.0, pulse_sigma=2.0, cutoff_start=6.0, cutoff_end=9.0,
    output_dt=0.5, snapshot_dt=2.0, observers=[10.0,30.0,50.0], kw...)
include("unit/test_grid_and_derivatives.jl")
include("unit/test_rk4.jl")
include("integration/test_method_of_lines.jl")
include("unit/test_geometry_and_constraints.jl")
include("unit/test_scalar_and_observers.jl")
include("unit/test_boundaries_and_analysis.jl")
include("integration/test_evolution.jl")
include("integration/test_constrained_evolution.jl")
include("integration/test_data_output.jl")
include("regression/test_previous_bugs.jl")
include("regression/test_legacy_equivalence.jl")
include("integration/test_five_plus_one.jl")
println("Core package tests complete. Run test/visual_smoke.jl with --project=viz separately.")
