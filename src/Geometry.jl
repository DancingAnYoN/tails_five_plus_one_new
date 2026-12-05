# Gauge reconstruction, exact Schwarzschild–Tangherlini data, Misner–Sharp mass
# and the horizon-locking law, for spacetime dimension D (spheres S^n, n = D-2)
# with J = r + f(t). D = 6 is the (5+1) case; D = 4 reproduces the (3+1) code.
module Geometry
using ..Types: Config, IA, IB, IPHI, IPI, KAPPA, sphere_dim, mass_from_mu
export schwarzschild_fields, schwarzschild_Bprime, fdot_horizon,
       lapse_shift, misner_sharp_mu, misner_sharp_mass, horizon_radius,
       horizon_mu, mmief_outgoing_delay, tangherlini_mu
"""
Mass parameter μ of a Tangherlini hole with horizon areal radius r_h:
the metric function is F(J) = 1 - μ/J^(D-3), so μ = r_h^(D-3).
"""
@inline tangherlini_mu(rh::Real, D::Integer) = rh^(D-3)

"""
    schwarzschild_fields(J, mu, D)

Vacuum Schwarzschild–Tangherlini values for f = 0 (exact stationary benchmark).

In vacuum the MMIEF gauge is ingoing Eddington–Finkelstein / Kerr–Schild
slicing, ds² = -dt² + dJ² + H(dt + dJ)² + J² dΩ²_(D-2) with H = μ/J^(D-3):

    a = √(1+H),  β = H/(1+H),  α = a(1-β) = 1/√(1+H),
    B = K^θ_θ = H/(J√(1+H)),   A = K^r_r = H'(2+H)/(2(1+H)^{3/2}),

with H' = -(D-3)H/J. At the horizon H = 1, so aJB = H = 1.
For D = 4, μ = 2M these are Marsa–Choptuik Eqs. (2.23)–(2.24).
"""
function schwarzschild_fields(J::Float64, mu::Float64, D::Integer)
    H = mu/J^(D-3)
    Hp = -(D-3)*H/J
    s = sqrt(1+H)
    return (a=s, B=H/(J*s), A=Hp*(2+H)/(2*(1+H)*s), beta=H/(1+H))
end

"""
Analytic radial derivative of the Schwarzschild–Tangherlini B component,

    ∂_J B = (B/J) [ -(D-2) + (D-3) H/(2(1+H)) ].

Used by `InitialData` to integrate only the deviation δB = B - B_Tangherlini.
"""
@inline function schwarzschild_Bprime(J::Float64, mu::Float64, D::Integer)
    H = mu/J^(D-3)
    B = H/(J*sqrt(1+H))
    return (B/J)*(-(D-2) + (D-3)*H/(2*(1+H)))
end

"""
Gauge reconstruction using J=r+f and incoming null slicing (PDF Eqs. 80–81).

From ∂_t J = β ∂_r J - αJB with J = r + f (so ∂_t f = β - αJB) and the
ingoing-null condition α = a(1-β):

    β = (ḟ + aJB)/(1 + aJB),   α = a(1-β) = a(1-ḟ)/(1 + aJB).

These are dimension independent. The RHS loops inline the same β formula;
this function is used by tests.
"""
function lapse_shift(a::Real,J::Real,B::Real,fdot::Real)
    q = a*J*B
    denominator = 1+q
    denominator>0 || error("Invalid gauge denominator (1+aJB)<=0")
    beta=(fdot+q)/denominator
    alpha=a*(1-beta)
    alpha>0 || error("Nonpositive lapse")
    return (alpha=alpha,beta=beta)
end
"""
Misner–Sharp mass parameter μ = J^(D-3) (1 - g^{μν}∂_μJ ∂_νJ)
                             = J^(D-3) (1 - 1/a² + J²B²),
using ∂_r J = 1 (Marsa–Choptuik Eq. 2.26 generalised). For Tangherlini it equals
μ = r_h^(D-3); an apparent horizon (aJB = 1) has μ = J^(D-3).
"""
@inline misner_sharp_mu(J,a,B,D::Integer) = J^(D-3)*(1-1/a^2+(J*B)^2)
"""Physical (G_D = 1) Misner–Sharp mass, (D-2)Ω_(D-2) μ/(16π); = (J/2)(…) in D = 4."""
@inline misner_sharp_mass(J,a,B,D::Integer) = mass_from_mu(misner_sharp_mu(J,a,B,D),D)
# Areal radius of the horizon, J_h = r_h + f; its mass parameter μ_h = J_h^(D-3).
@inline horizon_radius(p::Config,f::Real)=p.rh+f
@inline horizon_mu(p::Config,f::Real)=(p.rh+f)^(p.D-3)
"""
Horizon-locked coordinate growth rate, PDF Eq. (95) / Marsa–Choptuik Eq. (2.20):

    ḟ = κ_D J_h² (Φ + Π)² / [(D-2)(D-3) a_h²],

evaluated at grid row 1 (r = r_h). D = 4: 4π J²(Φ+Π)²/a²; D = 6: (2π/3) J²(Φ+Π)²/a².
This is the unique ḟ for which ∂_t(aJB) = 0 at r_h, given the evolution
equations and both constraints, so the apparent horizon aJB = 1 stays on the
grid point r_h while its areal radius J_h = r_h + f grows. Φ + Π is the
ingoing scalar characteristic variable: only ingoing flux feeds the hole, ḟ ≥ 0.
"""
@inline function fdot_horizon(u::Matrix{Float64}, f::Float64, p::Config)
    J = p.rh+f
    n = sphere_dim(p)
    return KAPPA/(n*(n-1))*(J/u[1,IA])^2*(u[1,IPHI]+u[1,IPI])^2
end

"""
    mmief_outgoing_delay(J, J_ref, rh, D) -> ΔT

Observer-time delay of a stationary outgoing null ray from areal radius J_ref
to J on a Schwarzschild–Tangherlini background with horizon radius rh. There
β = H/(1+H), H = (rh/J)^m with m = D-3, so outgoing rays move with
dJ/dT = 1 - 2β = (1-H)/(1+H), and

    ΔT = ∫ (1+H)/(1-H) dJ = (J - J_ref) + [G(J) - G(J_ref)],
    G(J) = (2 rh/m) Re Σ_{k=0}^{m-1} ω_k log(J/rh - ω_k),  ω_k = e^{2πik/m},

from the partial fractions 1/(x^m - 1) = (1/m) Σ ω_k/(x - ω_k). D = 4 gives
(J - J_ref) + 4M ln[(J-2M)/(J_ref-2M)] with rh = 2M. This is an ingoing
Eddington–Finkelstein time delay, not a tortoise-coordinate difference (which
measures Schwarzschild time and has half the logarithmic coefficient for D = 4).
"""
function mmief_outgoing_delay(J::Real, J_ref::Real, rh::Real, D::Integer)
    (J > rh && J_ref > rh) ||
        throw(ArgumentError("Both radii must lie outside the horizon radius rh"))
    m = D-3
    function G(x)
        s = zero(ComplexF64)
        for k in 0:m-1
            w = cis(2π*k/m)
            s += w*log(complex(x/rh) - w)
        end
        return 2*rh/m*real(s)
    end
    return (J - J_ref) + (G(J) - G(J_ref))
end

end # module Geometry
