using Test
using MMIEF
const G6=MMIEF.Geometry
using MMIEF.Types: IA, IB

# Tests specific to the (5+1) target, D = 6, n = D-2 = 4, horizon radius r_h = 1.

@testset "(5+1) Tangherlini identities" begin
    D=6; rh=1.0; mu=tangherlini_mu(rh,D)
    @test mu == 1.0
    @test MMIEF.unit_sphere_area(2) ≈ 4π
    @test MMIEF.unit_sphere_area(4) ≈ 8π^2/3
    @test mass_from_mu(1.0,6) ≈ 2π/3
    @test mass_from_mu(2.0,4) ≈ 1.0
    for J in (1.0,1.5,3.0,10.0,80.0)
        s=G6.schwarzschild_fields(J,mu,D)
        @test G6.misner_sharp_mu(J,s.a,s.B,D) ≈ mu rtol=1e-9   # J^3 amplifies roundoff
        g=G6.lapse_shift(s.a,J,s.B,0.0)
        @test g.beta ≈ s.beta atol=1e-12
        # analytic ∂_J B against a centred difference
        h=1e-5
        Bp=(G6.schwarzschild_fields(J+h,mu,D).B-G6.schwarzschild_fields(J-h,mu,D).B)/(2h)
        @test G6.schwarzschild_Bprime(J,mu,D) ≈ Bp rtol=1e-7
    end
    s=G6.schwarzschild_fields(rh,mu,D)
    @test s.a*rh*s.B ≈ 1.0 atol=1e-14          # apparent horizon aJB = 1
end

@testset "(5+1) vacuum RHS: 4th-order convergence to zero (no well-balancing)" begin
    # Validates the D = 6 a and B evolution equations, the momentum
    # constraint and the Tangherlini data against each other.
    function residual(dr)
        p=Config(dr=dr,rmax=21.0,tmax=1.0,pulse_amplitude=0.0,ko_strength=0.0,observers=[5.0])
        r=radial_grid(p); u=zeros(length(r),5)
        for i in eachindex(r)
            s=schwarzschild_fields(r[i],1.0,6); u[i,IA]=s.a; u[i,IB]=s.B
        end
        du=similar(u); w=MMIEF.Evolution.Workspace(r)
        MMIEF.Evolution.rhs!(du,u,0.0,p,w;subtract_background=false)
        m=5:length(r)-4
        return max(maximum(abs,du[m,IA]),maximum(abs,du[m,IB])),
               MMIEF.diagnostics(u,0.0,r,p).ham_l2
    end
    e1,h1=residual(0.025); e2,h2=residual(0.0125)
    @test e2 < 1e-6
    @test e1/e2 > 8
    @test h1/h2 > 10
    @test maximum(abs,MMIEF.vacuum_test(dr=0.125,rmax=40.0)) < 1e-10
end

@testset "(5+1) constrained initial data with a pulse" begin
    function ham(dr)
        p=Config(dr=dr,rmax=41.0,tmax=1.0,pulse_amplitude=1e-3)
        r,u=initial_data(p)
        return MMIEF.diagnostics(u,0.0,r,p), p
    end
    d1,p=ham(0.1); d2,_=ham(0.05)
    @test abs(d1.horizon_error) < 1e-12
    @test d1.mu_out > 1.0                     # the pulse adds positive mass
    @test d1.M_out ≈ mass_from_mu(d1.mu_out,6)
    @test d1.ham_l2/d2.ham_l2 > 8             # mass-parameter ODE ⇔ Hamiltonian constraint
    @test d2.scalar_constraint_l2 < 1e-6
end

@testset "(5+1) MMIEF outgoing delay" begin
    rh=1.0; J1=3.0; J2=30.0; n=40000; h=(J2-J1)/n
    g(J)=(1+(rh/J)^3)/(1-(rh/J)^3)
    integral=h/3*(g(J1)+g(J2)+4*sum(g(J1+(2k-1)*h) for k in 1:n÷2)+
                  2*sum(g(J1+2k*h) for k in 1:n÷2-1))
    @test isapprox(mmief_outgoing_delay(J2,J1,rh,6),integral;rtol=1e-10)
    # D = 4 closed form, rh = 2M
    M=0.7
    @test mmief_outgoing_delay(40.0,5.0,2M,4) ≈ 35.0+4M*log((40.0-2M)/(5.0-2M))
end

@testset "(5+1) evolution: horizon locking and short runs" begin
    # Pulse close to the hole so that matter crosses the horizon quickly.
    p=Config(rmax=40.0,dr=0.125,cfl=0.2,tmax=6.0,pulse_amplitude=2e-3,
             pulse_r0=3.5,pulse_sigma=0.5,cutoff_start=1.5,cutoff_end=2.5,
             observers=[5.0,10.0],output_dt=0.25,snapshot_dt=1.0)
    data=run_evolution(p;verbose=false)
    @test all(isfinite,data.final_state)
    @test data.shifts[end] > 0                       # the horizon grew
    @test issorted(data.shifts)                      # ḟ ≥ 0
    # aJB - 1 at r_h *before* projection converges to zero with resolution
    # only if ḟ is the correct D = 6 locking rate (PDF Eq. 131).
    fine=run_evolution(Config(p.D,p.rh,p.rmax,p.dr/2,p.cfl,p.tmax,p.pulse_r0,
        p.pulse_sigma,p.pulse_amplitude,p.cutoff_start,p.cutoff_end,p.ko_strength,
        p.output_dt,p.snapshot_dt,p.profile_stride,p.observers,p.check_mass_budget,
        p.mass_budget_fraction);verbose=false)
    e1=maximum(abs,data.horizon_preprojection); e2=maximum(abs,fine.horizon_preprojection)
    @test e1 < 1e-4
    @test e1/e2 > 4
    @test abs(data.shifts[end]-fine.shifts[end]) < 0.01*data.shifts[end]
    # Total mass is (approximately) conserved: what the horizon gained
    # came out of the scalar field.
    @test data.masses_h[end] <= data.masses_out[1] + 1e-4
    @test data.masses_h[end] > data.masses_h[1]

    vac=Config(rmax=30.0,dr=0.125,cfl=0.2,tmax=1.0,pulse_amplitude=0.0,
               observers=[5.0],output_dt=0.25,snapshot_dt=0.5)
    dv=run_constraint_solved(vac;verbose=false)
    @test maximum(abs.(dv.shifts)) < 1e-11
    @test maximum(abs.(dv.masses_h .- 2π/3)) < 1e-11
    @test maximum(abs.(dv.horizon_error)) < 1e-10
    dp=run_constraint_solved(Config(rmax=30.0,dr=0.125,cfl=0.2,tmax=1.0,
               pulse_amplitude=1e-4,observers=[5.0],output_dt=0.25,
               snapshot_dt=0.5);verbose=false)
    @test all(isfinite,dp.final_state)
    @test maximum(dp.ham_l2) < 1e-2
end
