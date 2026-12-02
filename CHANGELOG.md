# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [1.0.1] – 2026-12-02

Version 1.0.1 fixes the defects found in an external review (as pyclsp and pytmpinv 5.0.1).

### Fixed

- The bound tolerance of the bounded first step no longer has a floor of 1: it is `tolerance`·max|`b`| / max|`A`·`Z`| in the units of z (`tolerance` if `b` = 0) instead of `tolerance`·max(1, max|`b`| / max|`A`·`Z`|), which was absolute for data in small units (e.g. a table in units of 10⁻⁹), so that the bounded fit (at α = 1) no longer depends on the units of the data. Found in an external review.
- With `'zero_diagonal', true`, a `b` with more entries than the rows of `C` and `M` raises an error ("b must have … rows (C and M; the … zero-diagonal rows are appended), got ….") instead of dropping the surplus entries without notice. Found in an external review.
- `clspl2_corr` refits with the `cond_tolerance` of the fit (new attribute `cond_tolerance`) instead of the default, so that the condition numbers of the deletion fits use the cutoff of the baseline. Found in an external review.
- The error for an invalid `Z` says whether its shape is wrong or a `Z` of the right shape is not symmetric and idempotent (within `tolerance`).
- The check that `Z` is symmetric and idempotent is absolute, within `tolerance` (the entries of a projector are at most 1 in absolute value): a relative term of 10⁻⁵ (as in numpy's `allclose`) accepted e.g. `Z` = 0.999995 with `tolerance` = 10⁻¹², whose fit was *'optimal'* with ρ = 0 and a residual of 5·10⁻⁶. Found in an external review.
- Documentation: the cutoff of the Gram-matrix route is squared on the eigenvalues; `fixed` is the final working set of the first step (a free variable can also end at a bound); the t-test p-values are descriptive (the denominator is the Monte Carlo standard error).

## [1.0.0] – 2026-11-28

The first release: the MATLAB implementation of the CLSP 5.0 methodology of pyclsp 5.0.0 and rclsp 3.0.0 at α = 1, without toolboxes (also GNU Octave, tested with 11.3), after Stata's clspl2 2.0.0; the full version for every α is mclsp 1.0.0 (Stata's clsp). The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `clspl2` and `clspl2_solve`: the two-step CLSP estimator with the canonical form A = [C | S; M | Q] (AP (TM), CMLS (RP) and general problems), the iterated (`r` > 1), bounded (`bounds`, `slack_sign`) and scaled (`scale`) Step 1 on A_k (bounded-variable least squares verified by the KKT conditions, continued beyond `iteration_limit` as in Stata's `clspl2`) and Step 2 at α = 1, solved exactly by a dual semismooth Newton method and verified, with the fallback to zhat. The Newton direction is regularized, (B_F·B_Fᵀ + μ·I)⁻¹·F with μ = min(1, ‖F‖/s_0) and s_0 = max(s_u, ‖zhat0‖_∞); the step is the exact maximizer of the dual along it (a bisection over its breakpoints); a step that leaves the multipliers unchanged is rejected; and if the multipliers stall in floating point, the program is solved in the primal on the identified face, anchored at zhat, so that Step 2 converges also when the solution lies on the bounds. The convergence tolerances are relative to the scale of zhat, and non-finite inputs fail with a reason.
- `clspl2_corr`, `clspl2_ttest` (t-distribution by `betainc`) and `clspl2_summary`.
- Input validation with `mclspl2:input`: real numeric `C`, `S`, `M`, `b` and `Z` (also in refits; sparse ones as dense), real scalar options and flags, seeds in [0, 2^32 − 1], `sample_size` up to 2^31 − 1 (as pyclsp), and a fitted model for the diagnostics.
- Test suite `tests/test_mclspl2.m` (52 tests; reference fits and a correlogram of pyclsp 5.0.0, and the regressions of the release check).
