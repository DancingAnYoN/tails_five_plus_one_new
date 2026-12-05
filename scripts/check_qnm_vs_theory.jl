# Compare MMIEF scalar l=0 ringdown estimates with Schwarzschild–Tangherlini theory
# (D = 6 by default; the reference is chosen from the run's D).
# Run at project root:
#   julia --project=. scripts/check_qnm_vs_theory.jl results/standard
# Or in VS Code Julia REPL:
#   include("scripts/check_qnm_vs_theory.jl")
#   qnm_check("results/standard")
#
# No GLMakie required. Results are exploratory, not a QNM validation.

using MMIEF
using Printf

# Load interpretation code at top-level to avoid Julia 1.12 world-age issues.
include(joinpath(@__DIR__, "interpret_qnm_results.jl"))

# Fundamental scalar l = 0 Schwarzschild–Tangherlini QNM in units of the final
# horizon areal radius r_hf, ω r_hf = omegaR - i gamma, time dependence exp(-iωT)
# (MMIEF.scalar_l0_qnm_reference; D = 6: 0.8894397 - 0.5330988 i, computed with
# scripts/tangherlini_qnm.jl; D = 4: 2 × (0.110455 - 0.104896 i)).
#
# Fit windows are shifted between observers by MMIEF.mmief_outgoing_delay, the
# stationary outgoing null delay in observer time on the final Tangherlini
# background (ingoing-Eddington–Finkelstein time, not tortoise time). The
# delay is a heuristic window shift, not a QNM fit parameter.

# Fit five windows at each observer, print the fitted r_hf ω_R and r_hf γ with
# their percentage deviation from the reference mode, write qnm_comparison.csv
# into the run directory, then run the automatic interpretation.
function qnm_check(run_directory::AbstractString="results/standard")
    run_dir = abspath(run_directory)
    data = MMIEF.load_run(run_dir)
    p = data.settings
    L0 = p.rh                                  # time/length unit
    Lf = p.rh + data.shifts[end]               # final horizon areal radius r_hf
    isfinite(Lf) && Lf > 0 || error("Final horizon radius must be positive and finite")
    WR, WI = scalar_l0_qnm_reference(p.D)
    T = data.times .- data.shifts  # Asymptotically normalized time in MMIEF gauge.
    issorted(T) || error("Asymptotic times are not monotone")

    @printf("\nMMIEF scalar l=0 fundamental QNM comparison, D = %d\n", p.D)
    @printf("Run: %s\n", run_dir)
    @printf("Initial horizon radius r_h=%.9g, final r_hf=%.9g, final horizon mass M_f=%.9g\n",
            L0, Lf, data.masses_h[end])
    @printf("Reference (Tangherlini): r_hf*omega_R=%.7f, r_hf*gamma=%.7f\n", WR, WI)
    @printf("Reference physical frequencies: omega_R=%.9f, gamma=%.9f\n", WR/Lf, WI/Lf)
    @printf("T span [%.3f, %.3f] r_h\n", T[1]/L0, T[end]/L0)
    @printf("NOTE: These single-mode fits must be checked for window and resolution stability.\n")

    # Windows proposed at J = 15 r_h (pulse at r0 = 10, standard preset); shift
    # by the outgoing null travel time for the other observers. The D = 6 mode
    # e-folds in ~1.9 r_h, so the useful ringdown lasts only ~20-30 r_h.
    # Earlier windows (Tlo < 28 at J = 15) are still contaminated by the
    # prompt response and give 5-25 % errors.
    baseline_windows = ((28.0,46.0), (29.0,47.0), (30.0,48.0),
                        (31.0,49.0), (32.0,50.0))
    J_ref = 15*L0
    out_path = joinpath(run_dir, "qnm_comparison.csv")
    open(out_path, "w") do io
        println(io, "J_over_rh,Tlo_over_rh,Thi_over_rh,rhf_omegaR,rhf_gamma,omegaR_error_pct,gamma_error_pct,relative_fit_residual")
        for (j, J) in enumerate(p.observers)
            phi = data.signals[j]
            shift = mmief_outgoing_delay(J, J_ref, Lf, p.D)
            @printf("\nObserver J/r_h = %g (outgoing delay from J = 15 r_h: %.2f r_h)\n",
                    J/L0, shift/L0)
            @printf("  %12s %12s %13s %13s %12s %12s %12s\n",
                    "Tlo/r_h", "Thi/r_h", "r_hf*omegaR", "r_hf*gamma", "deltaR %", "deltaI %", "fit err")
            for (left, right) in baseline_windows
                tlo = L0*left + shift
                thi = L0*right + shift
                if tlo < T[1] || thi > T[end]
                    @printf("  %12.2f %12.2f  (window outside saved data)\n", tlo/L0, thi/L0)
                    continue
                end
                fit = MMIEF.fit_qnm(T, phi; tlo=tlo, thi=thi, mass=Lf, reference=(WR,WI))
                if fit === nothing
                    @printf("  %12.2f %12.2f  (insufficient data / fit failed)\n",tlo/L0,thi/L0)
                    continue
                end
                dR = 100*(fit.omegaM/WR - 1)
                dI = 100*(fit.gammaM/WI - 1)
                @printf("  %12.2f %12.2f %13.6f %13.6f %+12.2f %+12.2f %12.3g\n",
                        tlo/L0, thi/L0, fit.omegaM, fit.gammaM, dR, dI, fit.rel_error)
                @printf(io, "%.8g,%.8g,%.8g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                        J/L0, tlo/L0, thi/L0, fit.omegaM, fit.gammaM, dR, dI, fit.rel_error)
            end
        end
    end
    println("\nSaved comparison table: ",out_path)
    println("Do not identify a QNM from numerical proximity alone; require stability across windows, radii and resolutions.")
    QNMInterpretation.interpret_qnm(run_dir)
    return out_path
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    length(ARGS) <= 1 || error("Usage: julia --project=. scripts/check_qnm_vs_theory.jl [results/standard]")
    qnm_check(isempty(ARGS) ? "results/standard" : ARGS[1])
end
