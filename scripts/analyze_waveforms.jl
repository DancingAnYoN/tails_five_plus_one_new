# Print a quick single-mode ringdown fit for every observer of a saved run.
#   julia --project=. scripts/analyze_waveforms.jl results/standard
# Exploratory only; scripts/check_qnm_vs_theory.jl scans several fit windows.
using MMIEF
using Printf

function analyze_main(args::Vector{String}=ARGS)
    length(args)==1 || error("Usage: analyze_waveforms.jl <run_directory>")
    data=load_run(abspath(args[1]))
    # Observer time T = t - f; frequencies in units of the final horizon radius.
    times=data.times.-data.shifts
    p=data.settings
    M=p.rh+data.shifts[end]
    ref=scalar_l0_qnm_reference(p.D)
    println("Exploratory analysis only — validate convergence and fit windows.")
    for (j,J) in enumerate(data.settings.observers)
        phi=data.signals[j]
        @printf("J/r_h = %.2f; max |phi|=%.5e\n",J/p.rh,maximum(abs,phi))
        # Window starting 18 r_h after the direct outgoing signal from the
        # horizon reaches J (delay-shifted), 18 r_h long.
        lo=(18.0+J)*p.rh
        fit=fit_qnm(times,phi;tlo=lo,thi=min(lo+18*p.rh,times[end]),mass=M,reference=ref)
        if fit===nothing
            println("    QNM fit unavailable (short run).")
        else
            @printf("    exploratory r_hf omega_R=%.6f, r_hf gamma=%.6f (theory %.6f, %.6f), residual=%.3e\n",
                    fit.omegaM,fit.gammaM,ref[1],ref[2],fit.rel_error)
        end
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    analyze_main(ARGS)
end
