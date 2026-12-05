# MMIEF (5+1) — modular Julia Einstein–Klein–Gordon solver in six dimensions

Spherically symmetric, massless Einstein–Klein–Gordon evolution of a scalar
pulse falling onto a **(5+1)-dimensional Schwarzschild–Tangherlini black hole**
in minimally modified ingoing Eddington–Finkelstein (MMIEF) coordinates.
It is the (5+1) counterpart of
[`tails_three_plus_one`](https://github.com/DancingAnYoN/tails_three_plus_one):
the same Julia module structure, numerics and scripts, with the
dimension-dependent equations taken from the project notes
(`EINSTEIN_KELIN_GORDON_SYSTEM-4.pdf`, §5.1 and §5.3) and the overall flow of
Marsa & Choptuik, PRD 54, 4929 (1996) (gr-qc/9607034), generalised to D
dimensions.

- The spacetime dimension is a parameter, `Config(D=6)` by default. `D = 4`
  with `rh = 2` reproduces the original (3+1) code (the full (3+1) test-suite,
  including the frozen-legacy equivalence test, runs in this repository at D = 4).
- Units: G_6 = c = 1, κ = 8π; all lengths and times in units of the initial
  horizon areal radius **r_h = 1** (the (3+1) repository used units of M0 = 1).
- Metric `ds² = −α²dt² + a²(dr+βdt)² + J²dΩ₄²`, gauge `J = r + f(t)`,
  `α = a(1−β)`. What changes with D is listed in
  [EQUATIONS.md](EQUATIONS.md), with the derivation of the D-dimensional mass
  function, initial data, boundary conditions and references. The same content
  is in LaTeX in [EQUATIONS.tex](EQUATIONS.tex) (`pdflatex EQUATIONS.tex`; CI
  also builds the PDF as an artifact).
- Reference values for D = 6 (l = 0): QNM `ω r_h = 0.8894397 − 0.5330988 i`
  (computed with `scripts/tangherlini_qnm.jl`), late-time tail `φ ~ t^−10`
  (Cardoso et al. 2003).

Validation done so far (see "Validation status" below): unit/integration tests,
fourth-order convergence of the vacuum residual, horizon-locking drift
convergence, and a `--standard` run whose ringdown reproduces the D = 6 QNM to
≲ 0.5 % at three observers. The t^−10 tail is **not** resolved at the default
resolution (late-time values sit on a resolution-dependent numerical floor).

This remains a partially constrained research prototype, not a verified
high-order solver. Geometry and physics follow Marsa–Choptuik; the time
integrator is Method of Lines + RK4 with Hamiltonian projection at intermediate
stages and Tangherlini discrete residual subtraction.

## 0. Quickest route: one run for a chosen (T, J)

```powershell
julia --project=. scripts/run_TJ.jl 150 15          # T = 150 r_h, J = 15 r_h
julia --project=. scripts/run_TJ.jl 150 5,15,25     # several observers
julia --project=. scripts/run_TJ.jl 150 15 --dr 0.125 --no-plot
```

REPL: `include("scripts/run_TJ.jl"); run_TJ(150, 15)`.

Fit the tail `phi = A t^-gamma exp(B/t + C/t^2)` of a finished run (linear
least squares in `ln|phi|`; also prints simpler models and the dependence on
the window start, and writes `tail_fit.csv`, `tail_fit_J<J>.csv`):

```powershell
julia --project=. scripts/fit_tail.jl results/T150_J15_run --tmin 60
julia --project=viz scripts/render_tail.jl results/T150_J15_run   # fit shown in red
```

When `tail_fit.csv` exists, `tail_loglog.png` overlays the fitted curve and its
local exponent `gamma + B/t + 2C/t^2` as red dashed lines.

Fit the fundamental l = 0 ringdown together with that tail, extrapolated back
and scaled by a fitted `kappa`:
`phi = exp(-Gamma tau)(a cos omega tau + b sin omega tau) + kappa tail(t)`.
The script scans windows (default `[28, 46]` at J = 15, shifted to other
observers by the MMIEF delay), compares with fits that subtract or ignore the
tail, writes `ringdown_fit.csv` and `ringdown_fit_J<J>.csv`, and draws
`ringdown_J<J>.png` (needs `viz/`):

```powershell
julia --project=. scripts/fit_ringdown.jl results/T150_J15_run [--t1 28] [--t2 46] [--no-plot]
julia --project=viz scripts/render_ringdown.jl results/T150_J15_run   # redraw only
```

This runs the constraint-solved scheme (`a` and `A` from the constraints at
every RK4 stage, `B` evolved; see `CONSTRAINED_FORMULATION.md`) up to
coordinate time `t = T`. The outer boundary is placed automatically at
`rmax >= max(T + J + 10, 35)`, so no boundary signal can reach the observer. Results
go to `results/T150_J15_run/` (`results/T150_J5-15-25_run/`,
`results/T150_J15_dr0.125_run/` for the other examples), including
`phi_J15.csv` with `(t, varphi(t,J))` sampled every `0.1 r_h` and the tail
plot `tail_loglog.png` (needs the `viz/` environment, section 2). Rerunning
the same parameters overwrites the run files in that folder; other files you
put there are kept.

## 1. Install and run the numerical solver (no GLMakie needed)

Open the repository folder in VS Code, start a Julia REPL, and type:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
using MMIEF
include("run_simulation.jl")
main(["--smoke", "--vacuum"])
main(["--quick"])
```

Or from PowerShell inside the project root:

```powershell
julia --project=. scripts/run_simulation.jl --smoke --vacuum
julia --project=. scripts/run_simulation.jl --quick
```

Available simulation sizes are `--smoke`, `--quick`, `--standard`, `--long`;
add `--vacuum` for the Schwarzschild–Tangherlini vacuum. Results go into
`results/smoke_vacuum/`, `results/quick/`, etc.

On top of a size you can choose the observers and the run length (units of
`r_h`; both options also work with `scripts/run_constrained.jl`):

```powershell
julia --project=. scripts/run_simulation.jl --standard --J 15 --tmax 150
julia --project=. scripts/run_simulation.jl --long --J 5,15,25,50 --tmax=400
```

- `--J J1[,J2,...]`: fixed areal radii `J_obs` at which `varphi` is sampled
  (default `5,15,25`); each must satisfy `r_h < J_obs < rmax` of the preset.
- `--tmax T`: final **coordinate** time `t_max` (default: the preset value).
- With either option the results go to a folder named after the run, e.g.
  `results/standard_T150_J15/` or `results/constrained_long_T400_J5-15-25-50/`,
  so the preset folder `results/standard/` is never overwritten.
  Observer time `T=t-f` differs from `t` by `f = J_h - r_h` (≈ 4e-4 r_h for
  the default weak pulse).

Each observer gets a two-column file `phi_J<J>.csv` (header `t,phi`) holding
`(t, varphi(t,J_obs))` at every output sample (cadence `output_dt=0.1` in the presets). The
script warns when `t_max > rmax - J_obs`: after that time the outer boundary
can influence the observer, so use a larger preset for late-time tails.
In the REPL: `main(["--standard", "--J", "15", "--tmax", "150"])`.

Add `--plot` to also write `tail_loglog.png` into the run directory: log–log
`|varphi|` against `T=t-f` with a `T^-p` guide (p = 10 for D = 6), and the local power index
`p(T)=-d ln|varphi|/d ln T`. It runs `scripts/render_tail.jl` in a separate
process with the `viz/` environment (set up once, section 2); if that fails,
the run data are still saved. For an existing run directory:

```powershell
julia --project=viz scripts/render_tail.jl results/standard
```

**Do not** use `--no-movie` or `--no-gl` with the numerical runner: visualization
is now a separate process. This is intentional.

## 2. Install the separate GLMakie visualization environment

From the root folder in the Julia REPL:

```julia
using Pkg
Pkg.activate("viz")
Pkg.develop(path=abspath("."))
Pkg.instantiate()
```

If you use a fresh Julia REPL, the terminal equivalents are:

```powershell
julia --project=viz scripts/render_dashboard.jl results/quick
julia --project=viz scripts/render_movie.jl results/quick
```

These load **saved numerical results**; they do not rerun the PDE simulation.
Outputs include `dashboard.png` and `scalar_pulse_absorption.mp4`.
Add `--movie` to `render_dashboard.jl` to render the six-panel dashboard MP4.

When manually switching between the core and viz environments, activate the
right one with `Pkg.activate(".")` or `Pkg.activate("viz")`.

## 3. Tests

```julia
using Pkg
Pkg.activate(".")
Pkg.test()
```

Tests are grouped as `test/unit`, `test/integration`, and `test/regression`.
Core tests do not load GLMakie. For a separate OpenGL-dependent smoke test:

```powershell
julia --project=viz test/visual_smoke.jl
```

## 4. Data format

Every run directory contains:

- `config.toml`: parameters used in the run.
- `metadata.toml`: schema v2 (adds `D`, `rh`), coordinate and unit conventions.
- `diagnostics.csv`: horizon mass, outer Misner–Sharp mass (physical, G_6 = 1:
  M = 2πμ/3 with μ = J^3(1 − 1/a² + J²B²)) and constraint norms.
- `observers.csv`: long-format `(t,T_asymptotic,J_obs,phi)` time series.
- `phi_J<J>.csv`: one per observer, `(t,phi)` at that `J_obs` (same samples
  as `observers.csv`; not read by `load_run`).
- `snapshots.csv`: long-format `(t,f,r,J,Jphi)` movie input data, with
  `Jphi = J^((D-2)/2) φ` (J²φ for D = 6).
- `final_state.csv`: complete five-column evolved state at final time.

You can read it from any Julia process with `MMIEF.load_run("results/quick")`.
All CSV values are plain text and intended to be portable. Large `--long`
runs may create sizeable snapshot files; adjust `snapshot_dt` and
`profile_stride` if disk use becomes too high. **There is not yet a restart
checkpoint format**: final_state.csv alone cannot resume integration.

## 5. Source layout

- `src/Types.jl`, `Grid.jl`: configuration, field indexes, grid.
- `src/FiniteDifferences.jl`, `Integrators.jl`, `MethodOfLines.jl`: independent MoL methods.
- `src/Geometry.jl`, `ScalarField.jl`, `EinsteinEquations.jl`:
  continuum formulas in semi-discrete RHS form.
- `src/Constraints.jl`, `InitialData.jl`, `BoundaryConditions.jl`:
  constraint solve/projection, Gaussian, excision & outgoing boundaries.
- `src/Evolution.jl`: coupled RHS and run driver.
- `src/Diagnostics.jl`, `Observers.jl`, `DataOutput.jl`:
  monitoring, fixed-areal-radius sampling, versioned CSV/TOML.
- `src/Analysis.jl`: exploratory QNM and tail estimators.
- `viz/Dashboard.jl`, `PulseMovie.jl`: GLMakie (optional environment).
- `scripts/`: standalone runner, renderer and analysis commands.
- `legacy/MMIEFCore.jl`: frozen monolithic solver used for equivalence tests.

## Validation status

Run in this repository (Julia 1.13, Linux):

- `test/runtests.jl`: all original (3+1) tests pass at `D = 4, rh = 2`,
  including bit-level equivalence with `legacy/MMIEFCore.jl` (≤ 1e-9), plus the
  new (5+1) tests in `test/integration/test_five_plus_one.jl`:
  Tangherlini identities; the *unbalanced* discrete vacuum RHS of the D = 6
  equations converges to zero at fourth order (checks the D = 6 B-equation,
  momentum constraint and exact data against each other); the Hamiltonian
  residual of D = 6 pulse initial data converges (checks the D-dimensional
  mass equation); the horizon drift aJB − 1 before projection converges with
  resolution (checks the D = 6 horizon-locking coefficient κ/12);
  short baseline and constraint-solved D = 6 runs.
- `test/selftest_interpretation.jl` and the smoke runs of both solvers.
- `--standard` baseline run: fitted ringdown `r_hf ω ≈ 0.889 − 0.533 i`
  at J = 5, 15, 25 r_h vs. the independent spectral value
  0.8894397 − 0.5330988 i (`scripts/check_qnm_vs_theory.jl`, windows
  T ∈ [28, 50] at J = 15). Observer data at dr = 0.125 and 0.0625 agree to a
  few percent until T ≈ 60 r_h; later values (|φ| ≲ 1e-15) change with dr, so
  the D = 6 t^−10 tail is not resolved by the default presets.
- GLMakie scripts in `viz/` and `scripts/render_*.jl` were updated for r_h
  units and D-dependent references but **could not be run here** (no package
  server access); they parse, but run `julia --project=viz test/visual_smoke.jl`
  locally.

## Constraint-solved MMIEF alternative (new)

A new branch of the numerical method enforces the Hamiltonian radial mass
constraint and the momentum constraint at **every RK4 stage**, reconstructing
`a` and `A` rather than time-evolving `a`. The remaining Einstein variable
`B` continues to evolve. See [CONSTRAINED_FORMULATION.md](CONSTRAINED_FORMULATION.md)
for the precise distinction between this formulation and a strictly fully
constrained formulation, equations, tests, and known limitations.

```powershell
julia --project=. scripts/run_constrained.jl --smoke --vacuum
julia --project=. scripts/run_constrained.jl --quick
julia --project=. scripts/run_constrained.jl --standard
julia --project=viz scripts/render_constrained.jl results/constrained_standard --movie
```

