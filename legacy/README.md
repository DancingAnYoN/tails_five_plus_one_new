# Frozen legacy solver

> **(5+1) note.** This document was inherited from the (3+1) repository
> `tails_three_plus_one`. Formulas, numbers and units here are the D = 4 case
> (units of M0). In this repository the default is D = 6 with lengths in units of
> r_h; see `EQUATIONS.md` (repository root) for the D-dimensional equations and
> `README.md` for the current validation status.

This is an unmodified copy of the previous monolithic `MMIEFCore.jl` from
`MMIEF_RK4_GL` (RK4 multiplication and diagnostic fixes included). It is kept
only as a regression baseline; the active package lives in `src/`.

Do **not** include this file in ordinary simulations. It defines a separate
`MMIEFCore` module. The `test/regression/test_legacy_equivalence.jl` harness
loads it in a test process and compares outputs against the modular solver.
