# Approximate outgoing-wave conditions at the outer boundary r = r_max, after
# Marsa–Choptuik Eqs. (4.10)–(4.23), generalised to D dimensions (n = D-2).
# There is no explicit inner boundary condition: the horizon r_h is an outflow
# boundary (scalar speeds -1 and 1-2β_h = -ḟ ≤ 0), handled by the one-sided
# stencils in FiniteDifferences.deriv4!. All conditions here are approximate at
# finite radius; reflections must be checked by increasing r_max.
#
# Falloffs used (leading order at large J, Tangherlini H = μ/J^(n-1)):
#   φ:  J^(n/2) φ ~ F(J - ct)    (exact for n = 2; leading order for n = 4)
#   a:  a - 1 ~ μ/(2J^(n-1))  ⇒  J^(n-1)(a-1) outgoing   (MC 4.16, 4.20)
#   B:  B ~ μ/J^n             ⇒  J^n B outgoing          (MC 4.17, 4.21)
module BoundaryConditions
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD, sphere_dim
using ..Geometry: fdot_horizon
export outer_projection!, outer_rhs!
"""
Project only the incoming scalar characteristic at the distant outer boundary.

At r_max the incoming characteristic variable is Π + Φ (speed -1). With
k = n/2, the Sommerfeld condition (∂_t + c ∂_r)(J^k φ) = 0 with outgoing speed
c = 1 - 2β gives

    (1-β)(Π + Φ) + k(1 - 2β + ḟ) φ/J = 0      (MC Eq. 4.11 for k = 1).

Only Π at the last grid point is changed.
"""
function outer_projection!(u::Matrix{Float64}, f::Float64, p::Config, r::Vector{Float64})
    i = length(r)
    k = sphere_dim(p)/2
    fd = fdot_horizon(u,f,p)
    q = u[i,IA]*(r[i]+f)*u[i,IB]
    den = 1+q
    den > 0 || error("Outer gauge denominator <= 0")
    beta = (fd+q)/den
    omb = 1-beta
    omb > 0 || error("Outer lapse factor <= 0")
    c = 1-2beta     # outgoing radial null speed
    u[i,IPI] = -u[i,IPHI] - k*(fd+c)*u[i,IFIELD]/((r[i]+f)*omb)
    return nothing
end

"""Outer radial RHS following Marsa–Choptuik's approximate outgoing conditions.
Precomputed derivatives are passed explicitly; this routine is not the source
of their discretization.

Overwrites the RHS at the last grid point with outgoing advection conditions
(c = 1 - 2β, k = n/2), each a Sommerfeld condition on a quantity with the
expected falloff:
  a: (∂_t + c∂_r)[J^(n-1)(a-1)] = 0
  B: (∂_t + c∂_r)[J^n B]        = 0
  Φ: radial derivative of the condition on J^k φ, using ∂_r c = -2∂_r β:
     ∂_t Φ = -cΦ' - (k(ḟ+c) - 2J∂_rβ)Φ/J + k(ḟ+c+2J∂_rβ)φ/J²
     (MC Eq. 4.10 for n = 2).
The φ row keeps its interior RHS.
"""
function outer_rhs!(du,u,J,beta,fd,dAmetric,dB,dPhi,dBeta,n::Integer)
    i=size(u,1)
    k=n/2
    Ji=J[i]; b=beta[i]; c=1-2*b
    du[i,IA] = -c*dAmetric[i]-(n-1)*(fd+c)*(u[i,IA]-1)/Ji
    du[i,IB] = -c*dB[i]-n*(fd+c)*u[i,IB]/Ji
    du[i,IPHI] = -c*dPhi[i]-(k*(fd+c)-2*Ji*dBeta[i])*u[i,IPHI]/Ji +
                  k*(fd+c+2*Ji*dBeta[i])*u[i,IFIELD]/Ji^2
    # Placeholder that keeps Π + Φ fixed within a stage; outer_projection!
    # then imposes its actual value after each stage.
    du[i,IPI] = -du[i,IPHI] # projection enforces actual Pi value
    return nothing
end
end # module BoundaryConditions
