# Equations implemented in MMIEF — (5+1)-dimensional version

The same content is available in LaTeX in [EQUATIONS.tex](EQUATIONS.tex);
keep the two files in sync.

References:

- P. Rykała, *Wonders of Self-Gravitating Scalar Fields* (project PDF
  `EINSTEIN_KELIN_GORDON_SYSTEM-4.pdf`), Part 5: §5.1 (general D) and §5.3
  (D = 6). Equation numbers "PDF (n)" below refer to it.
- R. L. Marsa and M. W. Choptuik, *Black-hole–scalar-field interactions in
  spherical symmetry*, Phys. Rev. D **54** 4929 (1996), gr-qc/9607034
  ("MC (n)"). The code follows its flow: MMIEF gauge, horizon excision and
  locking, constraint-based reconstruction, mass-aspect function,
  Schwarzschild-type initial-data ansatz and outgoing boundary conditions —
  generalised here to D dimensions.

The code is written for general spacetime dimension `D = Config.D` (spheres
S^n, **n = D − 2**). The default and target of this repository is **D = 6,
n = 4**; `D = 4, rh = 2` reproduces the original (3+1) repository bit-for-bit
up to round-off (checked by `test/regression/test_legacy_equivalence.jl`).

## 1. Conventions and gauge

G_D = c = 1, signature (−,+,…,+), MTW curvature conventions,
`K_ij = −½ L_n γ_ij`, κ ≡ κ_D = 8π.

\[
 ds^2=-\alpha^2dt^2+a^2(dr+\beta\,dt)^2+J^2d\Omega^2_{n},\qquad
 J(t,r)=r+f(t),\qquad \alpha=a(1-\beta)\qquad\text{(PDF 71–76).}
\]

\[
 A=K^r{}_r,\quad B=K^\theta{}_\theta,\quad K=A+nB,\quad
 \Phi=\partial_r\varphi,\quad \Pi=\frac a\alpha(\partial_t\varphi-\beta\Phi).
\]

Radial null speeds are −1 (ingoing) and 1−2β (outgoing), independent of D.
The gauge relations are dimension independent (PDF 78–81, MC 2.6):

\[
 \beta=\frac{\dot f+Q}{1+Q},\qquad \alpha=\frac{a(1-\dot f)}{1+Q},\qquad Q=aJB .
\]

## 2. Evolved equations (D general; D = 6 in brackets)

\[
\boxed{\begin{aligned}
 \dot a&=-a^2(1-\beta)A+(a\beta)' ,\\
 \dot B&=\beta B'+a(1-\beta)B\,(A+nB)
     +\frac{(n-1)(1-\beta)}{J^2}\Big(a-\frac1a\Big)+\frac{\beta'}{aJ}
     \quad[\,A+4B,\ 3(1-\beta)\,],\\
 \dot\Phi&=[\beta\Phi+(1-\beta)\Pi]' ,\\
 \dot\Pi&=J^{-n}\big[J^{n}(\beta\Pi+(1-\beta)\Phi)\big]'-\frac{n\dot f}{J}\Pi
     \quad[\,J^4\,],\\
 \dot\varphi&=\beta\Phi+(1-\beta)\Pi ,\\
 \dot f&=\left.\frac{\kappa}{n(n-1)}\frac{J^2}{a^2}(\Phi+\Pi)^2\right|_{r_h}
     \quad[\,\kappa J^2(\Phi+\Pi)^2/(12a^2) = \tfrac{2\pi}{3}J^2(\Phi+\Pi)^2/a^2\,].
\end{aligned}}
\]

PDF (85), (87)/(123), (88)–(90)/(124)–(126), (95)/(131). The Π equation is
the conservative form ∂_t(JⁿΠ) = ∂_r[Jⁿ(βΠ+(1−β)Φ)] expanded with ∂_t J = ḟ.
It is equivalent to PDF (91)/(127), ∂_tΠ = ∂_r[βΠ+(1−β)Φ] + n(1−β)(aBΠ+Φ/J):
use ḟ = β − (1−β)Q.

The A evolution equation PDF (86)/(122) is **not** integrated: as in the
(3+1) code (and MC Sec. IV), A is taken from the momentum constraint.

Implementation: `src/EinsteinEquations.jl` (a, B), `src/ScalarField.jl`
(Φ, Π, φ), `src/Geometry.jl` (`fdot_horizon`).

## 3. Constraints and the mass parameter

Hamiltonian and momentum constraints (PDF 82–84; D = 6: PDF 118–120):

\[
\begin{aligned}
 a'&=-\frac{n-1}{2J}(a^3-a)-\frac{a^3J}{2}B\,\big(2A+(n-1)B\big)
     +\frac{\kappa aJ}{2n}(\Phi^2+\Pi^2),\\
 B'&=\frac{A-B}{J}+\frac{\kappa}{n\,a}\Phi\Pi
 \quad\Longleftrightarrow\quad A=B+JB'-\frac{\kappa J}{n\,a}\Phi\Pi .
\end{aligned}
\]

**Misner–Sharp mass parameter** (generalising MC 2.25–2.27). Define

\[
 \mu(t,r)=J^{\,n-1}\big(1-g^{\mu\nu}\partial_\mu J\partial_\nu J\big)
        =J^{\,n-1}\Big(1-\frac1{a^2}+J^2B^2\Big),
\]

which equals the Tangherlini parameter μ (metric function 1 − μ/J^{D−3}) in
vacuum. Physical (ADM-normalised, G_D = 1) mass:
M = (D−2) Ω_{D−2} μ /(16π); Ω_4 = 8π²/3, so **M = 2πμ/3 for D = 6** and
M = μ/2 for D = 4.

*Derivation of the radial mass equation.* With X = 1 − 1/a² + J²B² and
J' = 1, μ' = J^{n−2}[(n−1)X + JX'], and JX' = 2Ja'/a³ + 2J²B² + 2J³BB'.
Insert the Hamiltonian constraint in the form
2Ja'/a³ = (κJ²/n)(Φ²+Π²)/a² − (n−1)X − 2J²AB and the momentum constraint
2J³BB' = 2J²B(A−B) + (2κJ³B/(na))ΦΠ. All geometric terms cancel:

\[
 \boxed{\;\mu'=\frac{\kappa J^{n}}{n}\Big[\frac{\Phi^2+\Pi^2}{a^2}+\frac{2JB}{a}\Phi\Pi\Big]\;}
 \qquad (D=4,\ \mu=2m:\ \text{MC 2.27}).
\]

The Hamiltonian projection integrates μ outward from the horizon value
μ(r_h) = J_h^{n−1} (aJB = 1) with RK4 and sets
a = (1 − μ/J^{n−1} + J²B²)^{−1/2} (`Constraints.project_hamiltonian!`).

## 4. Exact Schwarzschild–Tangherlini data (vacuum benchmark)

In vacuum MMIEF is ingoing Eddington–Finkelstein / Kerr–Schild slicing,
ds² = −dt² + dJ² + H(dt+dJ)² + J²dΩ²_n with H = μ/J^{n−1} (μ = r_h^{n−1}):

\[
 a=\sqrt{1+H},\quad \beta=\frac H{1+H},\quad \alpha=\frac1{\sqrt{1+H}},\quad
 B=\frac{H}{J\sqrt{1+H}},\quad A=\frac{H'(2+H)}{2(1+H)^{3/2}},\quad H'=-\frac{(n-1)H}{J},
\]
\[
 \partial_JB=\frac BJ\Big[-n+\frac{(n-1)H}{2(1+H)}\Big].
\]

For D = 4, μ = 2M this is MC (2.23)–(2.24). At J = r_h, H = 1 and aJB = 1.
These satisfy all equations of §2–3; this is tested by the unbalanced
discrete RHS converging to zero at fourth order
(`test/integration/test_five_plus_one.jl`).

## 5. Horizon locking

The outgoing expansion is θ₊ = (n/J)(1/a − JB) (PDF 92/128); a marginally
outer-trapped sphere has Q = aJB = 1. Requiring ∂_t Q|_{r_h} = 0 and using the
evolution equations and both constraints gives PDF (95)/(131),
ḟ = κJ²(Φ+Π)²/(n(n−1)a²) at r_h. Numerically, the drift of aJB − 1 at the
horizon over one unprojected RK4 step converges to zero with resolution
(tested), which checks the D = 6 coefficient 1/12.

## 6. Initial data (MC Sec. V, generalised)

At t = 0, f = ḟ = 0 and J = r. The scalar profile is the (3+1) code's
φ = ε χ(r) exp[−(r−r₀)²/σ²] with a C^∞ cutoff χ vanishing near the horizon.

*Ingoing pulse (assumption).* MC use the exact flat-space ingoing wave
φ = F(t+r)/r. In D dimensions the analogue used here is
**J^{n/2}φ = F(t+J)**, giving ∂_tφ = Φ + (n/2)φ/r and

\[
 \Pi=\frac{\partial_t\varphi-\beta\Phi}{1-\beta}=\Phi+\frac n2\,(1+aJB)\,\frac{\varphi}{r}.
\]

For n = 2 this is exact in flat space; for n = 4 (D = 6) the flat-space
ingoing solution is J²φ = F + O(F'/J), so the pulse is ingoing to leading
order in σ/r₀ and carries a small outgoing admixture.

*Geometry.* Following MC (5.5), K^r_r is fixed by the vacuum form with the
local mass parameter, A = A_Tangherlini(r; μ(r)), and (μ, B) are integrated
outward from μ(r_h) = r_h^{n−1}, B(r_h) = B_Tangherlini(r_h) with the mass
equation of §3 and the momentum constraint. Only the deviations
δμ = μ − μ₀, δB = B − B_T(μ₀) are integrated, so vacuum data are exact.

## 7. Outer and inner boundaries (MC 4.10–4.23, generalised)

- Inner boundary: the apparent horizon r = r_h is an outflow boundary;
  one-sided fourth-order stencils, nothing imposed.
- Outer boundary: Sommerfeld conditions (∂_t + c∂_r)(·) = 0, c = 1 − 2β, on
  quantities with the expected large-J falloff:
  J^{n/2}φ, J^{n−1}(a − 1) (since a − 1 ≈ μ/(2J^{n−1})) and JⁿB (B ≈ μ/Jⁿ).
  With k = n/2 the scalar conditions are

\[
 (1-\beta)(\Pi+\Phi)+k\,\frac{1-2\beta+\dot f}{J}\varphi=0,
\]
\[
 \dot\Phi=-c\Phi'-\frac{k(\dot f+c)-2J\beta'}{J}\Phi+k\frac{\dot f+c+2J\beta'}{J^2}\varphi ,
\]

  and \(\dot a=-ca'-(n-1)(\dot f+c)(a-1)/J\), \(\dot B=-cB'-n(\dot f+c)B/J\).
  For D = 6 the scalar condition is only leading order (J²φ is not exactly
  advected in five space dimensions), so reflections must be checked by
  increasing r_max. No sponge filter is used (MC used one); the (3+1) code's
  KO dissipation is kept.

## 8. Numerical discretization (unchanged from the (3+1) code)

Fixed grid r_i = r_h + (i−1)Δr, fourth-order centred differences with
fourth-order one-sided edges, sixth-difference KO dissipation, method of
lines with classical RK4 and Courant number C = Δt/Δr. Two solver paths:
`run_evolution` (a and B evolved, a re-projected on the Hamiltonian
constraint at every stage) and `run_constraint_solved` (a always from the
constraint). Well-balancing subtracts the discrete RHS of the exact
Tangherlini background.

## 9. Waveforms, QNMs and tails

Observers at fixed areal radius J_obs sit at r_obs(t) = J_obs − f(t);
observer time T = t − f. Units: lengths and times in r_h (Config.rh = 1).

- Stationary outgoing null delay (window shifts):
  ΔT = ∫(1+H)/(1−H) dJ; closed form via roots of unity in
  `mmief_outgoing_delay(J, J_ref, rh, D)` (D = 4:
  ΔJ + 4M ln[(J−2M)/(J_ref−2M)]).
- Fundamental l = 0 scalar QNM of Schwarzschild–Tangherlini, in units of the
  final horizon radius r_hf, exp(−iωT):

  | D | ω r_h |
  |---|---|
  | 4 | 0.2209099 − 0.2097914 i (= 2 × (0.110455 − 0.104896 i) in M) |
  | 5 | 0.5338356 − 0.3833754 i |
  | 6 | **0.8894397 − 0.5330988 i** |

  Computed by `scripts/tangherlini_qnm.jl` (hyperboloidal Chebyshev
  collocation of the ingoing-EF radial equation; digits stable from N = 30
  to 60; the D = 4 entry reproduces the standard value).
- Late-time tail at fixed radius (Cardoso, Yoshida, Dias, Lemos,
  hep-th/0307122): φ ~ t^{−(2l+3D−8)} for even D > 4, i.e. **t^{−10} for
  l = 0, D = 6** (black-hole induced; no flat-space contribution);
  t^{−(2l+D−2)} for odd D; Price t^{−3} for D = 4.

## 10. Typos/inconsistencies found in the sources

- PDF (29), (65): the last term in the bracket is 2J²AB (printed as 2JAB);
  (82) is consistent with 2J²AB.
- PDF §5.3.1 repeats "The angular metric evolution equation gives" before
  (116); (116)–(117) follow from combining (115) with α = a(1−β).
- PDF (60)/(95) "derivation TBD": the coefficient κ/((D−2)(D−3)) is the one
  for which aJB − 1 at r_h stays constant to truncation error (checked
  numerically for D = 6 in the tests).
