# Run configuration and the column layout of the method-of-lines state.
module Types
export Config, IA, IB, IPHI, IPI, IFIELD, SimulationState, fieldview,
       KAPPA, sphere_dim, unit_sphere_area, mass_from_mu, mu_from_mass

# Einstein coupling κ_D = 8πG_D with G_D = 1 (MTW conventions, PDF Eq. 4).
const KAPPA = 8π

# Run configuration. Lengths and times are in geometrized units (G_D = c = 1).
# The spacetime dimension D is a parameter: D = 6 is the (5+1) target of this
# repository, D = 4 reproduces the original (3+1) code (with rh = 2, i.e. M = 1).
# The defaults are for D = 6 with initial horizon areal radius rh = 1, so all
# lengths and times can be read in units of r_h.
Base.@kwdef struct Config
    D::Int = 6                     # spacetime dimension (D >= 4); spheres are S^(D-2)
    rh::Float64 = 1.0              # initial apparent-horizon areal radius; grid starts at r = rh
    rmax::Float64 = 300.0          # outer boundary in the grid coordinate r
    dr::Float64 = 0.0625           # radial spacing; (rmax - rh)/dr must be an integer
    cfl::Float64 = 0.25            # Courant number C = dt/dr (reduced if speeds exceed 1)
    tmax::Float64 = 200.0          # final coordinate time t
    pulse_r0::Float64 = 10.0       # centre r0 of the Gaussian scalar pulse
    pulse_sigma::Float64 = 1.0     # width σ in exp[-(r - r0)²/σ²]
    pulse_amplitude::Float64 = 1e-4  # amplitude ε; 0 gives a vacuum Tangherlini run
    cutoff_start::Float64 = 3.0    # pulse is exactly zero for r <= cutoff_start ...
    cutoff_end::Float64 = 4.5      # ... and unmodified for r >= cutoff_end
    ko_strength::Float64 = 0.06    # Kreiss–Oliger dissipation coefficient σ_KO
    output_dt::Float64 = 0.25      # cadence of diagnostics and observer samples
    snapshot_dt::Float64 = 1.0     # cadence of radial profile snapshots
    profile_stride::Int = 4        # snapshots keep every profile_stride-th grid point
    observers::Vector{Float64} = [5.0, 15.0, 25.0]  # fixed areal radii J_obs (absolute values)
    # Fail early when the horizon mass exceeds the initial outer mass by
    # far more than can be attributed to truncation error. A weak, isolated
    # ingoing pulse cannot increase the BH mass by many solar/geometric units.
    check_mass_budget::Bool = true
    mass_budget_fraction::Float64 = 0.01
end

# Dimension of the symmetry spheres, n = D - 2 (n = 4 in 5+1).
@inline sphere_dim(p::Config) = p.D - 2
"""Area of the unit k-sphere, Ω_k = 2π^((k+1)/2)/Γ((k+1)/2) (Ω_2 = 4π, Ω_4 = 8π²/3)."""
function unit_sphere_area(k::Integer)
    # Γ at integer or half-integer argument, without SpecialFunctions.
    x = (k+1)/2
    g = isinteger(x) ? factorial(big(Int(x)-1)) :
        sqrt(big(π))*prod(big(j - 0.5) for j in 1:Int(x-0.5); init=big(1.0))
    return Float64(2*big(π)^x/g)
end
"""
Physical (ADM-normalised, G_D = 1) mass of a mass parameter μ, where the
Tangherlini metric function is 1 - μ/J^(D-3):  M = (D-2) Ω_(D-2) μ / (16π).
D = 4: M = μ/2.  D = 6: M = 2πμ/3.
"""
@inline mass_from_mu(mu::Real, D::Integer) = (D-2)*unit_sphere_area(D-2)*mu/(16π)
@inline mu_from_mass(M::Real, D::Integer) = M/mass_from_mu(1.0, D)

# Column indices of the state matrix u[i, column], row i = grid point r_i:
# radial metric a, angular curvature B = K^θ_θ, Φ = ∂_r φ, Π, and φ itself.
const IA, IB, IPHI, IPI, IFIELD = 1, 2, 3, 4, 5

"""Full method-of-lines state: five radial fields and scalar horizon shift."""
mutable struct SimulationState
    fields::Matrix{Float64}   # N × 5 matrix, columns indexed by IA ... IFIELD
    f::Float64                # horizon shift f(t); areal radius J = r + f
end
"""Read-only named field-column accessor (without copying)."""
function fieldview(state::SimulationState, name::Symbol)
    index = Dict(:a=>IA, :B=>IB, :Phi=>IPHI, :Pi=>IPI, :phi=>IFIELD)
    haskey(index,name) || throw(ArgumentError("Unknown field $name"))
    return view(state.fields,:,index[name])
end
end # module Types
