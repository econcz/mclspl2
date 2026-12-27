# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [1.1.4] – 2026-12-28

The code and the results are unchanged.

### Changed

- A new cover image with a symbol and the name of the package: `resources/mclspl2.png` for the README, the `.mltbx` and File Exchange and `doc/mclspl2.png` (small) for GNU Octave. It is now stored in the repository, and `resources/extensions.json` names it for the Add-On Manager of MATLAB.
- The version references in the README name 1.1.4.


## [1.1.2] – 2026-12-07

The code and the results are unchanged.

### Changed

- The `.mltbx` of the GitHub release carries the File Exchange metadata: tags and a cover image.
- The version references in the README name 1.1.2.


## [1.1.1] – 2026-12-07

The code and the results are unchanged.

### Added

- The MATLAB package definition `resources/mpackage.json`: name, version, identifier (that of the `.mltbx`), release compatibility (R2016b or later), for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`).
- A File Exchange badge and the installation from File Exchange, the `.mltbx` of the GitHub release and conda and with GNU Octave's `pkg install` in the README.

### Changed

- The version references in the README name 1.1.1.


## [1.1.0] – 2026-12-07

Version 1.0.0 republished under a new number for MATLAB Central File Exchange, which does not accept a version twice. The code and the results are unchanged.

### Changed

- The version references in the help text, README and test headers name 1.1.0.
- The GNU Octave package is published as mclspl2-1.1.0.tar.gz.


## [1.0.0] – 2026-12-06

The first release: the MATLAB implementation of the CLSP methodology of rclsp 3.1.0 and pyclsp 5.1.0 at α = 1, without toolboxes (also GNU Octave, tested with 11.3), after Stata's clspl2 2.1.0; the full version for every α is mclsp (Stata's clsp). This amended release replaces the earlier 1.0.0 (2026-11-28) and 1.0.1 (2026-12-02), which implemented the methodology of pyclsp 5.0.0/5.0.1 and rclsp 3.0.0/3.0.1; their behavior is cited below where 1.0.0 changes it. The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `clspl2` and `clspl2_solve`: the two-step CLSP estimator with the canonical form A = [C | S; M | Q] (AP (TM), CMLS (RP) and general problems), the iterated (`r` > 1), bounded (`bounds`, `slack_sign`) and scaled (`scale`) Step 1 on A_k and Step 2 at α = 1, solved exactly by a dual semismooth Newton method, verified and polished, with the fallback to zhat.
- Step 1: zhat0 and the least-squares solutions on the free columns are refined once in the rows of A_k (iterative refinement: the SVD mixes the rows at the rounding level of the largest ones); exact zero rows of A·Z are left out of A_k (an inconsistent one adds b_i² to ρ² and `residual`², and they do not count in the default cutoff; `sv_discarded` is padded with zeros to min(m, n) − `rank` values).
- The bounded Step 1 (Lawson–Hanson/Stark–Parker BVLS, in the basis U_k) with componentwise tolerances: a variable is released when its KKT violation exceeds the rounding level of its own gradient, f_j = (|A_k|ᵀe)_j / w_j, built from the rounding levels e_i of its own rows (10·eps·((n_i + 1)·(|A_k|·|z| + |b|)_i + (|A_k|·σ)_i), plus 30·eps·(|U_k|·Σ_k·|V_k|ᵀ·|z|)_i for a truncated A_k), and a solution is accepted when every violation is within tol_j = max(`tolerance`·(|A_k|ᵀ(|A_k|·|z| + |b|))_j / w_j, f_j); the bound tolerance is per variable (`tolerance` times its size in its smallest row, at least the rounding level of its rows); a clipped variable whose clip changes a row by more than its rounding level is fixed and the free set solved again; a cycle whose point passes the verification ends with *'converged'*. The fallback (a failing cycle, `iteration_limit` passes or a failed verification) continues the active set with Bland's rule for at most 10·n passes (*'bvls fallback'*, with a warning), as in Stata's clspl2.
- Step 2 in the correction y = (u − u_hat)/s_d from the bounded Step 1 fit, solved twice (with exact bounds and with bounds relaxed by 10⁻¹⁰ times each variable's size, the counterpart of the OSQP tolerance of rclsp and pyclsp); the variables that a row holds at a bound are set to it; the anchor is returned without a solver only if each of its components and every row is met in its own terms; every row of the result is checked within sqrt(`tolerance`) of its terms plus its floor fl_i, and the error in the units of z and the objective are checked normwise.
- The α = 1 polish on the active set (every row in its own terms, the variables that an unmet row needs released, a point reached by a release certified at the rounding level, three detection thresholds) and, with a diagonal Z, the exact polish (a primal active-set method); their small linear programs are solved by a dense bounded-variable two-phase simplex method. `status.polish` is `true` or `false` (`[]` if Step 2 is skipped), and `status.retry` is reported (always empty: there are no solver retries).
- Connected blocks: with r = 1 (or without M rows) and a diagonal Z, the connected blocks of A·Z are solved apart when their scales differ by more than 10⁶, each at its own scales with the singular-value cutoff of the whole model, and the results and statuses are assembled as in rclsp; a warning reports a connected block whose rows differ in scale by more than 10¹² (the supported range).
- `clspl2_corr`, `clspl2_ttest` and `clspl2_summary`; the refits of the diagnostics keep the settings of the fit, `cond_tolerance` included.
- Input validation with `mclspl2:input` and the messages of rclsp: real numeric `C`, `S`, `M`, `b` and `Z` (also in refits; sparse ones as dense), real scalar options and flags, `bounds` (a complex endpoint: "bounds must be real, not complex."; lo = Inf or hi = −Inf: the message for malformed bounds), seeds in [0, 2^32 − 1], `sample_size` up to 2^31 − 1, and a fitted model for the diagnostics.
- Help texts (`help clspl2` etc.) with the topics of rclsp's manual pages (syntax, options, details, returns, warnings and troubleshooting, errors, limitations, references, see also, examples).
- Huge `iteration_limit` values are capped at 2³¹ − 1 as in rclsp. A refit with a nonempty cell array as its right-hand side reports an input error.
- Test suite `tests/test_mclspl2.m` (137 tests, MATLAB and GNU Octave): reference fits and a correlogram of pyclsp, the examples of the changes of rclsp 3.1.0 and pyclsp 5.1.0 at α = 1, the certification cases of Stata's clspl2 2.1.0 and the regressions of the earlier release checks.

### Changed (compared with 1.0.1)

- The tolerances of the bounded Step 1 are componentwise instead of one normwise tolerance tol_g = `tolerance`·min(max(1, ‖A_kᵀb‖_∞), ‖A_k‖_F·‖b‖₂) and one bound tolerance `tolerance`·max|b| / max|A·Z|: totals and a known diagonal (10⁸, 1, 1, 1) with bounds (0, 2·10⁸) gave the unit cells 0 and ρ = 3, *'converged'* and *'optimal'*; C = I₂, b = (10⁸, 1) gave zhat = (10⁸, 0); C = I₂, b = (1, 10¹⁵) with 0 ≤ x₁ ≤ 2 gave zhat = (0, 10¹⁵), ρ = 1; the rows x₁ = −1, x₂ = 1, x₁ + x₂ = 0, x₃ = 10⁸ with x ≥ 0 gave x₂ = 1 instead of 0.5.
- Step 2 checks every row in its own terms instead of ‖A_k z − w*‖₂ ≤ sqrt(`tolerance`)·f: for x + y = 0, y + z = 1, t = 10⁸ and x ≥ 0, the clipped anchor (0, 1/3, 2/3, 10⁸), which misses the first row by 100 %, was returned as *'optimal'* (*'none (anchor feasible)'*). `status.polish` is a logical (1.0.1: *'n/a'*).
- The residual signs of `r` > 1 count as 0 within `tolerance`·(|b_M| + |M|·|x|)_i, in the terms of each row, instead of `tolerance`·max(‖b‖₂, ‖M·x‖₂).
- The final verification failure messages and the BVLS warnings have the texts of rclsp 3.1.0 (*'… a row of A_k*z = w* is unmet by … times its tolerance'*, *'… the active set was continued with Bland's rule (N passes)'*).

### Fixed (compared with 1.0.1)

- The line search of the dual Newton method ignores breakpoints from components of Bᵀd within the rounding of the product, |(Bᵀd)ᵢ| ≤ 8·eps·‖Bᵀd‖ (as in mclsp, where such a breakpoint near t = 10¹⁵ sent GNU Octave's Step 2 into a stall). A genuine breakpoint of such a small component is dropped as well, so that the search is exact only on the pieces between the breakpoints it keeps; if it then finds no maximizer, the trial step is t = 1. A trial step is halved until it passes the Armijo test or a rounding guard (a smaller ‖F‖ with the dual lower by no more than its rounding), at most down to 10⁻¹⁰ of the first trial and only while λ still changes; if the Newton direction gives no accepted step, the gradient direction is tried, and if neither does, the iterations stop and the face solve and the verification decide. The 2694 parity fits are unchanged on both MATLAB releases; in GNU Octave one fit (`bat1/ap101`) changes by 2·10⁻⁷ relative with a slightly smaller residual.
- `clspl2_ttest`: `p_one_right` is P(T ≥ t), computed directly, instead of 1 − `p_one_left`, which was 0 for a large t.
- `nrmse`, `r2_partial`, `nrmse_partial` and the column lengths of `scale` are computed without overflow or underflow (each vector scaled exactly by the power of 2 of its largest entry): a 2 × 2 table with two known cells, scaled by s, gave NRMSE `Inf` and R² `NaN` at s = 10⁻¹⁷⁰ and NRMSE 0 and R² `NaN` at 10¹⁵⁵; C = [s, 2s], b = s with `scale` gave x = (0.2, 0.4) at s = 10⁻¹⁷⁰ and (0, 0) with rank 0 at 10¹⁵⁵ instead of (0.5, 0.25). An exactly constant b has sd = 0: b = (0.1, 0.1, 0.1) gave NRMSE 5.9·10¹⁵ and R² −3.5·10³¹ instead of `Inf` and `NaN`. (MATLAB's `norm`, used for ρ, `residual`, `eq_error` and the bands, was already range-safe; mclspl2 now uses its own scaled norm for them as well.)
- From 1.0.1 (kept): the bound tolerance has no floor of 1; with `zero_diagonal`, a surplus entry of b is an error; `clspl2_corr` refits with the fitted `cond_tolerance`; the check of Z is absolute within `tolerance` and its error message says whether the shape is wrong.
