# Constraint-satisfying initial slice (Marsa–Choptuik Sec. V, generalised to D
# dimensions): Schwarzschild–Tangherlini hole with horizon radius rh plus a
# nearly ingoing Gaussian scalar pulse, at t = 0 with f(0) = 0 (so J = r).
module InitialData
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD, KAPPA, sphere_dim
using ..Grid: radial_grid
using ..Geometry: schwarzschild_fields, schwarzschild_Bprime, tangherlini_mu
using ..ScalarField: gaussian
export initial_data
"""
Initial constraint ODEs for δμ = μ - μ0 and δB = B - B_Tangherlini(μ0), with
the Marsa–Choptuik ansatz (their Eq. 5.5) that K^r_r takes its vacuum
Tangherlini form with μ0 replaced by the local Misner–Sharp mass parameter μ(r).
Evolving only differences exactly preserves the vacuum initial-data background.

Scalar data (n = D-2): a nearly ingoing pulse, J^(n/2) φ = F(t + J).
For D = 4 this is Marsa–Choptuik's exact flat-space ingoing wave φ = F(t+r)/r;
for D = 6 the flat ingoing solution is J²φ = F(t+J) + O(F'/J), so the
data are ingoing to leading order in σ/r0 (small contamination by an outgoing
piece of relative size ~ σ/r0). Then ∂_t φ = Φ + (n/2)φ/r and
Π = (∂_t φ - βΦ)/(1-β) = Φ + (n/2)(1+q)φ/r with q = aJB and 1/(1-β) = 1+q at ḟ = 0.

Returns (∂_r δμ, ∂_r δB) from the mass-parameter equation and the momentum
constraint ∂_r B = (A-B)/J + κΦΠ/(n a).
"""
function initial_ode(r::Float64, dmu::Float64, dB::Float64, p::Config)
    D = p.D; n = sphere_dim(p)
    mu0 = tangherlini_mu(p.rh, D)
    mu = mu0 + dmu
    B = schwarzschild_fields(r,mu0,D).B + dB
    inva2 = 1 - mu/r^(n-1) + (r*B)^2
    (isfinite(inva2) && inva2 > 0) || error("Non-positive initial inverse a² at r=$r")
    a = inv(sqrt(inva2))
    A = schwarzschild_fields(r,mu,D).A        # ansatz: A = A_Tangherlini(r; μ(r))
    phi, Phi = gaussian(r,p)
    q = a*r*B
    (1+q > 0) || error("Initial gauge denominator failed")
    Pi = Phi + (n/2)*(1+q)*phi/r
    mup = KAPPA/n*r^n*((Phi*Phi+Pi*Pi)/(a*a) + 2*(r*B/a)*Phi*Pi)
    Bp = (A-B)/r + KAPPA/n*Phi*Pi/a - schwarzschild_Bprime(r,mu0,D)
    return mup,Bp
end

"""
Build the initial state `(r, u)` on the grid of `p`.

Integrates (δμ, δB) outward from the horizon, where δμ = δB = 0 so that
μ(r_h) = r_h^(D-3), B(r_h) = 1/(√2 r_h) and aJB = 1. The scalar field vanishes inside
the cutoff, so for a vacuum run (ε = 0) the slice is exactly Schwarzschild.
"""
function initial_data(p::Config)
    r = radial_grid(p)
    n = length(r)
    u = Matrix{Float64}(undef, n, 5)
    dm = Vector{Float64}(undef, n)
    dB = Vector{Float64}(undef, n)
    dm[1] = 0.0
    dB[1] = 0.0 # a_h J_h B_h=1 for the Schwarzschild reference
    h = p.dr
    nd = sphere_dim(p)
    mu0 = tangherlini_mu(p.rh, p.D)
    # Classical RK4 in r for the two coupled constraint ODEs.
    @inbounds for i in 1:n-1
        x = r[i]
        m0, b0 = dm[i], dB[i]
        k1m,k1b = initial_ode(x,m0,b0,p)
        k2m,k2b = initial_ode(x+h/2,m0+h*k1m/2,b0+h*k1b/2,p)
        k3m,k3b = initial_ode(x+h/2,m0+h*k2m/2,b0+h*k2b/2,p)
        k4m,k4b = initial_ode(x+h,m0+h*k3m,b0+h*k3b,p)
        # `2k2m` means 2*k2m (identifier, not a numeric literal).
        dm[i+1] = m0 + h*(k1m+2k2m+2k3m+k4m)/6
        dB[i+1] = b0 + h*(k1b+2k2b+2k3b+k4b)/6
    end
    # Assemble the state columns from μ, B and the pulse.
    @inbounds for i in 1:n
        J = r[i]
        mui = mu0 + dm[i]
        Bi = schwarzschild_fields(J,mu0,p.D).B + dB[i]
        a = inv(sqrt(1 - mui/J^(nd-1) + (J*Bi)^2))
        phi,Phi = gaussian(J,p)
        Pi = Phi + (nd/2)*(1+a*J*Bi)*phi/J
        u[i,IA] = a
        u[i,IB] = Bi
        u[i,IPHI] = Phi
        u[i,IPI] = Pi
        u[i,IFIELD] = phi
    end
    return r,u
end

end # module InitialData
