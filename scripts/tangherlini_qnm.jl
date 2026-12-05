using LinearAlgebra
# l=0 scalar QNMs of Schwarzschild–Tangherlini (r_h = 1) via hyperboloidal
# Chebyshev collocation in x = 1/J. R = exp(2iω g(J)) J^{-n/2} S(x).
function qnms(D, N)
    n = D-2
    c = n==2 ? 1.0 : 0.0                       # g(J) = J + c ln J
    xs = [(1+cos(pi*k/N))/2 for k in 0:N]      # Chebyshev-Gauss-Lobatto on [0,1]
    # differentiation matrix on [0,1]
    cc = [ (k==0||k==N) ? 2.0 : 1.0 for k in 0:N] .* [(-1.0)^k for k in 0:N]
    X = repeat(xs,1,N+1); dX = X - X'
    Dm = (cc*(1 ./ cc)') ./ (dX + I); Dm = Dm - Diagonal(vec(sum(Dm,dims=2)))
    D2 = Dm*Dm
    L0 = zeros(ComplexF64,N+1,N+1); L1 = similar(L0); L2 = similar(L0)
    for (k,x) in enumerate(xs)
        F = 1 - x^(n-1); g = 1 + c*x
        A0_0 = F*n*(2-n)/4 - n*(n-1)*x^(n-1)/2
        A1_1 = 2im*(2F*g - 1)
        A0_1 = -2im*c*F + 2im*(n-1)*g*x^(n-2)
        A0_2 = n==2 ? 4*(1+x) : 4*x^(n-3)
        e = zeros(N+1); e[k] = 1
        L0[k,:] = F .* (x^2 .* D2[k,:] .+ 2x .* Dm[k,:]) .- (n-1)*x^n .* Dm[k,:] .+ A0_0 .* e
        L1[k,:] = A1_1 .* (-Dm[k,:]) .+ A0_1 .* e
        L2[k,:] = A0_2 .* e
    end
    m = N+1
    A = [zeros(m,m) I; -L0 -L1]; B = [I zeros(m,m); zeros(m,m) L2]
    ev = eigvals(A, B)
    ev = filter(w -> isfinite(w) && real(w) > 0.01 && imag(w) < 0 && abs(w) < 10, ev)
    sort(ev, by = w -> -imag(w))
end
D = parse(Int, ARGS[1])
for N in (30, 40, 50, 60)
    println(N, "  ", round.(qnms(D,N)[1:min(end,3)], digits=7))
end
