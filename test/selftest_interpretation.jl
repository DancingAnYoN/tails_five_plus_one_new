# Smoke tests with synthetic fits: can run without the MMIEF package or GLMakie.
include(joinpath(@__DIR__, "..", "scripts", "interpret_qnm_results.jl"))

function write_fixture(dir::String; bad=false)
    open(joinpath(dir,"config.toml"),"w") do io
        println(io,"D = 6\nrh = 1.0")
    end
    open(joinpath(dir,"diagnostics.csv"),"w") do io
        println(io,"t,T_asymptotic,f,M_h")
        for t in 0:1:150
            println(io,"$t,$t,0.0,2.0943951")
        end
    end
    open(joinpath(dir,"qnm_comparison.csv"),"w") do io
        println(io,"J_over_rh,Tlo_over_rh,Thi_over_rh,rhf_omegaR,rhf_gamma,omegaR_error_pct,gamma_error_pct,relative_fit_residual")
        for J in (5.0,15.0,25.0), (i,lo) in enumerate((28.0,29.0,30.0,31.0,32.0))
            w = bad ? 1.2 : 0.8894397 * (1.0 + 0.001 * (i-3))
            g = bad ? 0.8 : 0.5330988 * (1.0 + 0.001 * (3-i))
            resid = bad ? 0.5 : 0.03
            println(io,"$J,$lo,$(lo+18.0),$w,$g,0,0,$resid")
        end
    end
end

mktempdir() do dir
    write_fixture(dir)
    result = QNMInterpretation.interpret_qnm(dir)
    @assert isfile(result.report)
    @assert isfile(result.summary)
    @assert result.observers == 3
    goodreport = read(result.report,String)
    @assert occursin("Plausible candidate (not confirmed)",goodreport)
    @assert occursin("0.8894397",goodreport)
    @assert occursin("0.5330988",goodreport)
end

mktempdir() do dir
    write_fixture(dir;bad=true)
    result = QNMInterpretation.interpret_qnm(dir)
    badreport = read(result.report,String)
    @assert occursin("Inconclusive / needs inspection",badreport)
    @assert occursin("real frequency differs",badreport)
end

println("Synthetic interpretation self-tests passed")
