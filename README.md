# mclspl2 — Convex Least Squares Programming for MATLAB (α = 1)

**Convex Least Squares Programming (CLSP)** is a two-step estimator for solving underdetermined, ill-posed or structurally constrained least-squares problems. It combines pseudoinverse-based estimation with convex-programming correction; mclspl2 implements the Ridge correction (α = 1), solved exactly without toolboxes. The cutoff on small singular values (`'rcond'`), the condition-number diagnostics and the verification of the correction make ill-conditioning visible and controllable; they do not remove the sensitivity of an ill-conditioned problem itself (see [Limitations](#limitations)). All rows of the system, the constraint rows included, are fitted in least squares; only bounds on the unknowns and the signs of the slack variables are enforced exactly (see [How CLSP Works](#how-clsp-works) and [Limitations](#limitations)). The package also provides numerical stability analysis and CLSP-specific diagnostics, including partial R², normalized RMSE (NRMSE), Monte Carlo t-tests for mean NRMSE, and heuristic condition-number-based sensitivity bands. All calculations use double precision.

The method is described in Bolotov (2025), see [Bibliography](#bibliography). Version 1.0.0 of mclspl2 implements the methodology of version 5.0.0 of the Python package [pyclsp](https://github.com/econcz/pyclsp) and version 3.0.0 of the R package [rclsp](https://cran.r-project.org/package=rclsp) with Step 2 at α = 1 (Ridge), like Stata's `clspl2`. It requires no toolboxes, and it also runs in GNU Octave (tested with 11.3; Octave 7 is not supported, see [MATLAB-Specific Differences](#matlab-specific-differences)). The full version (every α, Optimization Toolbox) is [mclsp](https://github.com/econcz/mclsp), like Stata's `clsp`. The [MATLAB-specific differences](#matlab-specific-differences) are listed below. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

## Contents

- [Installation](#installation)
- [How CLSP Works](#how-clsp-works): [Problem Types](#problem-types), [The Canonical Form](#the-canonical-form), [Notation](#notation), [Step 1](#step-1-pseudoinverse-estimate), [Step 2](#step-2-convex-correction), [Diagnostics](#diagnostics)
- [Examples](#examples):
  [1. CMLS (RP)](#1-quick-example-cmls-rp),
  [2. Non-Negativity Bounds](#2-ap-tm-with-non-negativity-bounds),
  [3. Inequality Constraints](#3-inequality-constraints-via-s-and-slack_sign),
  [4. Step 2](#4-step-2-ρ-residual-and-status),
  [5. Diagnostics](#5-diagnostics-clspl2_summary-clspl2_corr-clspl2_ttest),
  [6. Subspace Restriction](#6-subspace-restriction-with-z),
  [7. Residual-Sign Refinement](#7-residual-sign-refinement-r--1),
  [8. Truncation](#8-truncation-of-small-singular-values-rcond),
  [9. Grouped Totals and a Zero Diagonal](#9-ap-tm-with-grouped-totals-and-a-zero-diagonal),
  [10. Reading the Results](#10-reading-the-results),
  [11. Column Scaling](#11-column-scaling-scale)
- [User Reference](#user-reference): [`clspl2` and `clspl2_solve`](#estimator-clspl2-and-clspl2_solve), [the model struct](#the-model-struct), [`clspl2_corr`](#correlogram-clspl2_corr), [`clspl2_ttest`](#t-test-clspl2_ttest), [`clspl2_summary`](#summary-clspl2_summary), [errors and warnings](#errors-and-warnings-mclspl2input-mclspl2warn)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [MATLAB-Specific Differences](#matlab-specific-differences)
- [What's New in 1.0.1](#whats-new-in-101)
- [What's New in 1.0.0](#whats-new-in-100)
- [Citing](#citing)
- [Acknowledgements](#acknowledgements) · [Bibliography](#bibliography) · [License](#license)

## Installation

```matlab
addpath('path/to/mclspl2')
```

mclspl2 requires MATLAB R2016b or later (no toolboxes) or GNU Octave 11.

## How CLSP Works

### In Plain Terms

CLSP writes a problem as one linear system `A`z = `b`. Its rows are of two kinds: *constraint rows* (`C`), such as known totals or linear restrictions on the unknowns, and *model rows* (`M`), such as observations of a regression or known cells of a table. Inequality restrictions are written as equalities with an additional slack variable (`S`).

The system is usually underdetermined (more unknowns than independent equations), inconsistent (no exact solution), or both. CLSP solves it in two steps:

1. **Step 1** computes a least-squares solution with a pseudoinverse, the minimum-norm one among all least-squares solutions (restricted to a subspace `Z` if one is given). If `bounds` on the unknowns are set, the bounded least-squares problem is solved by bounded-variable least squares (BVLS), an active-set method that moves variables to and from their bounds.
2. **Step 2** (optional) keeps the best achievable fit of Step 1 fixed and, among all solutions that attain it, chooses the one closest to the unbounded pseudoinverse estimate `zhat0` (the Step 1 solution before bounds and slack signs are enforced, not the bounded Step 1 fit) in the Ridge (L2) sense (α = 1; pyclsp and mclsp also offer Lasso (L1) and Elastic Net), subject to the bounds. Without bounds and signed slacks, the two coincide.

Both steps work with the numerical range of `A`: singular values below a relative cutoff (`rcond`) are treated as zero. Afterwards, the package reports condition numbers, goodness-of-fit statistics, a row-deletion correlogram of the constraint rows, t-tests on the NRMSE, heuristic sensitivity bands and a cross-validation of α over the model rows.

Please note that all rows of `A`, the constraint rows `C` included, are fitted *in least squares*: in an inconsistent system, the fit of the `C` rows is traded off against the fit of the `M` rows. Only `bounds` on x and the sign of the `S` slacks (`slack_sign`) are enforced exactly; a signed slack does not make its row a hard equality or inequality (see Example 3). A hard-constraint mode (`C`x + `S`y = `b`_C imposed exactly) is not implemented.

### Problem Types

The argument `problem` of `clspl2` selects how `A` is built. The type is recognized by a substring of the lower-cased string (*'ap'*, *'tm'*, *'cmls'* or *'rp'* anywhere in it, so that, e.g. *'tmp'* also selects AP); the default `'problem', ''` is a general problem.

- **General problems** (`'problem', ''`): `A` = [`C` `S` 0; `M` 0 `Q`] is assembled from the supplied blocks, at least one of `C` and `M`; missing blocks are zero blocks of conformable size (no `S` means no slack columns, no `C` means no constraint rows). `b` is `b`_C followed by `b`_M. Examples 6–8 are general problems.
- **AP (TM): allocation and tabular-matrix problems** (`'problem', 'ap'` or `'tm'`): the unknowns are the cells of a matrix X ∈ ℝ^{m×p}, x is X stored row by row, and `x` is returned as an `m` × `p` matrix. The constraint rows are built from `m`, `p`, `i` and `j`: `m`/`i` row-sum rows (each covering `i` consecutive rows of X) and `p`/`j` column-sum rows (each covering `j` consecutive columns), with `b` starting with these totals; a supplied `C` (with `m`·`p` columns) is appended below them, and `M` holds the model rows, e.g. the selection of known cells. `'zero_diagonal', true` adds the min(`m`, `p`) model rows x_kk = 0 and appends the zeros to `b` itself; these rows are least-squares rows like all others, so an exact zero requires `bounds` with lo = hi = 0 (Example 9). Examples 2, 4 and 9 are AP (TM) problems.
- **CMLS (RP): regression-type problems** (`'problem', 'cmls'` or `'rp'`): `A` is assembled from the supplied `C`, `S` and `M` exactly as for a general problem, but both `C` and `M` are required, e.g. `M` = a regression design matrix with `b`_M = y and `C` = linear restrictions on the coefficients. Examples 1, 3, 5 and 10 are CMLS (RP) problems.

For related problem classes, see the author's companion packages [mtmpinv](https://github.com/econcz/mtmpinv) (tabular matrix problems) and [mlppinv](https://github.com/econcz/mlppinv) (linear programming via regularized least squares), which are documented separately.

### The Canonical Form

```text
A z = b,      A = [ C  S  0 ]      z = [ x     ]      b = [ b_C ]
                  [ M  0  Q ]          [ y     ]          [ b_M ]
                                       [ y_res ]
```

- x ∈ ℝⁿ are the unknowns of interest (for AP (TM) problems, the m × p matrix X stored row by row, n = m·p), returned as `x`;
- `C` (k × n) are the constraint rows with right-hand side `b`_C; for AP (TM) problems, the row- and column-sum rows are built automatically from `m`, `p`, `i`, `j`, and a user-supplied `C` is appended below them;
- `S` (k × s) holds the coefficients of the slack variables y of the constraint rows, e.g. S_ii = +1 for a "≤" row and S_ii = -1 for a "≥" row, which is a restriction only if the slacks are signed (`'slack_sign', true`);
- `M` (l × n) are the model rows with right-hand side `b`_M, e.g. a regression design matrix or the selection of known cells in an AP (TM) problem;
- `Q` (l × l) holds the coefficients of the residual slacks y_res of the model rows; it is empty (no columns) unless `r` > 1 and is rebuilt by every fit, see [Residual-Sign Refinement](#residual-sign-refinement-r--1);
- `Z` is a symmetric idempotent matrix (a projector) on the space of z; with `Z` = I (the default), Step 1 uses the Moore–Penrose inverse, otherwise the Bott–Duffin inverse restricts the Step 1 estimate to the range of `Z`.

The slack components (y, y_res) are returned together as `y`; `S_idx` gives the column range of y in `A`.

### Notation

| Symbol | Meaning | In the package (`model <- clsp(...)`) |
|---|---|---|
| `A` | canonical design matrix [`C` `S` 0; `M` 0 `Q`] | `model.A`; `model.A_base` without `Q` |
| `b` = (`b`_C, `b`_M) | right-hand side: constraint rows, then model rows | `model.b` |
| `C` | constraint rows, k × n | `model.A(1:k, 1:n)`, `model.C_idx` = [k n] |
| `S` | coefficients of the slacks y of the constraint rows, k × s | columns `model.S_idx(1):model.S_idx(2)` of `A` (none if the second index is smaller) |
| `M` | model rows, l × n | `model.A((k + 1):(k + l), 1:n)` |
| `Q` | coefficients of the residual slacks y_res of the model rows, l × l (only for `r` > 1) | last l columns of `model.A` |
| `Z` | projector on the space of z (`Z` = I: Moore–Penrose; otherwise Bott–Duffin) | `model.Z` |
| z = (x, y, y_res) | all unknowns: x (n), the slacks y (s) and the residual slacks y_res | `model.z`; `model.x`; `model.y` = (y, y_res) |
| `A`_k | `A`·`Z` with the singular values σ ≤ `rcond`·σ_max set to zero (from the SVD `A`·`Z` = UΣVᵀ; U_k, Σ_k, V_k are the retained parts); `A`·`Z`·D with `'scale', true` | `model.rank`, `model.sv_discarded` |
| zhat0 | unbounded Step 1 estimate `A`_k⁺`b` (D·`A`_k⁺`b` with `'scale', true`), the anchor of Step 2 | `model.zhat0` |
| zhat | Step 1 estimate: zhat0 without bounds, otherwise the bounded least-squares (BVLS) solution on `A`_k | `model.zhat` |
| w* | fitted vector `A`_k·zhat, the target of Step 2 (`A`_k z = w*) | not stored; see `model.rho` and `model.status.eq_error` |
| ρ | ‖`b` − w*‖₂, the smallest residual within the numerical range of `A` under the bounds | `model.rho` |
| α | weight of the Step 2 objective (0: Lasso, 1: Ridge, in between: Elastic Net); always 1 in mclspl2 | `model.alpha` |
| m, p | dimensions of X in AP (TM) problems (n = m·p) | `model.x` is `m` × `p` |
| k | number of constraint rows (for AP (TM), the built totals plus the rows of a supplied `C`); the subscript k of `A`_k, U_k, Σ_k, V_k refers to the retained singular values, not to this number | `model.C_idx(1)` |
| n, s, l | numbers of unknowns x, of slacks y, and of model rows | `model.C_idx(2)`, `model.S_idx`, `size(model.A, 1)` − k |

### Step 1: Pseudoinverse Estimate

```text
A_k   = U_k Σ_k V_kᵀ    (SVD of A·Z, singular values σ ≤ rcond·σ_max set to zero)
zhat0 = A_k⁺ b
```

One numerical-rank policy is used throughout: `A`_k, i.e. `A`·`Z` with the singular values σ ≤ `rcond`·σ_max set to zero (computed from one SVD), replaces `A`·`Z` in the Step 1 estimate, in the bounded least-squares problem (including its reduced free-column problems) and its KKT check, in the target w* and ρ, and in the Step 2 constraint. No second cutoff is applied anywhere: a direction kept in `A`_k is kept in every reduced problem of the bounded first step. The default cutoff (`'rcond', false`) is sqrt(max(size(`A`))·eps), which reproduces the effective cutoff of the normal-equations form and is robust to the structural rank deficiency of AP (TM) problems; `'rcond', true` uses `tolerance`, and a number is used as given. The effective rank is reported in `rank` and the discarded singular values in `sv_discarded` (empty if none). zhat0 equals the Bott–Duffin form (`Z`·`A`ᵀ`A`·`Z`)⁺`Z`·`A`ᵀ`b` with the cutoff squared on its eigenvalues (a cutoff τ on the singular values of `A`·`Z` is τ² on the eigenvalues of the Gram matrix `Z`·`A`ᵀ`A`·`Z`; the same numeric cutoff on the eigenvalues discards more: for `A` = diag(1, 10⁻⁵), `b` = (1, 1) and τ = 10⁻⁸, the SVD gives (1, 10⁵), whereas 10⁻⁸ on the eigenvalues gives (1, 0)), but does not square the condition number of `A`·`Z`. For `Z` = I, zhat0 is the minimum-norm least-squares solution of `A`_k z = `b`, which is that of `A`z = `b` when no singular value is discarded.

A discarded singular value is treated as an exact zero: for example, with `A` = diag(1, 10⁻⁹) and `b` = (1, 2), the default cutoff gives x = (1, 0) and ρ = 2, although (1, 2·10⁹) fits `b` exactly. Unbounded variables (`'bounds', [-Inf Inf]`) are the same problem as no bounds and give identical results.

#### Bounds and Signed Slacks (Bounded-Variable Least Squares)

If `bounds` on x with a finite side are set and/or `'slack_sign', true` (S-slacks ≥ 0), Step 1 solves the bounded least-squares problem

```text
min ‖b − A_k z‖₂   subject to   lb ≤ z ≤ ub   (z restricted to the coordinates admitted by Z)
```

by bounded-variable least squares (the Lawson–Hanson active-set method in the bounded form of Stark and Parker). The iterates are always feasible:

1. Start from a feasible point: a variable with an infinite side, or with 0 inside its bounds, is free at the point of [lb, ub] nearest to 0; any other variable is fixed at the bound nearest to 0 (a variable with lo = hi is fixed throughout).
2. Solve the least-squares problem on the free columns F with the fixed values v moved to the right-hand side, z_F = (U_kᵀ`A`_k,F)⁺ U_kᵀ(`b` − `A`_k,B v), i.e. on the columns of `A`_k expressed in the orthonormal basis U_k of its range (which is exact, since `A`_k = U_k Σ_k V_kᵀ, and keeps rounding noise outside the range of `A`_k from entering the reduced problem). The pseudoinverse uses only a machine-precision cutoff, max(size)·eps relative to the largest singular value of U_kᵀ`A`_k,F itself, not a cutoff tied to σ_max of `A`. For example, with `A` = [[1, 10⁻⁸], [0, 0]], `b` = (1, 0) and x₁ fixed at 0 (`'bounds', [0 0; 0 Inf]`), the remaining column has the singular value 10⁻⁸, which belongs to the retained direction of `A`_k, and x₂ = 10⁸ fits `b` exactly. If z_F lies within the bounds (up to tol_b = `tolerance`·max|`b`| / max|`A`·`Z`| in the units of z, `tolerance` if `b` = 0, i.e. divided by the column factor d_j in u = D⁻¹z with `'scale', true`; max|`b`| for a matrix of 0/1 such as a table; with `tolerance`·max(1, max|`b`|), `C` and `b` in units of 10⁹ gave tol_b = 44.7 for the bounds −0.3 ≤ x ≤ 0.9, and the active set returned x₃ = 0.9 instead of −0.3; with a floor of 1, `tolerance`·max(1, ·), tol_b was absolute for data in small units, e.g. a table in units of 10⁻⁹), accept it. Otherwise, step from the current point toward z_F up to the first blocking bound (interpolation), fix the blocking variables at that bound, and repeat 2.
3. Check the KKT conditions with the column-weighted gradient g_j = a_jᵀ(`A`_k z − `b`) / w_j, where a_j is column j of `A`_k and w_j = ‖a_j‖₂ / max_k ‖a_k‖₂ its length relative to the longest column (w_j = 1 for a zero column). The weighting makes the check independent of the units of a single column: with `C` = [1, −10⁻⁹], `b` = −1 and 0 ≤ x ≤ 10¹², the raw gradient of x₂ at (0, 0) is only 10⁻⁹, yet x₂ = 10⁹ fits `b` exactly; in the preparation of pyclsp 5.0.0, (0, 0) was returned as *'converged'* with residual 1. A variable fixed at its lower bound with g_j < −tol_g, or at its upper bound with g_j > tol_g (tol_g = `tolerance`·min(max(1, ‖`A`_kᵀ`b`‖_∞), ‖`A`_k‖_F·‖`b`‖₂), with ‖`A`_k‖_F² for `b` = 0, so that rescaling `C` and `b` by a common factor does not change the result), could improve the fit by moving into the interior. If there is none, verify the full KKT conditions (4.); otherwise, release the one with the largest violation and go to 2.
4. Verify the result by the full KKT conditions on the `A`_k problem: |g_j| ≤ tol_g for the free variables, g_j ≥ −tol_g at a lower bound and g_j ≤ tol_g at an upper bound. tol_g follows `tolerance`, so a tighter `tolerance` is enforced on the free variables as well. The largest violation of the returned zhat is reported in `status.kkt_error` (without bounds, max|g_j| of zhat0).

Each pass (2 and 3) counts against `iteration_limit`. mclspl2 has no solver-based fallback (pyclsp uses `scipy.optimize.lsq_linear(..., method="bvls")` here, see [MATLAB-Specific Differences](#matlab-specific-differences)): as in Stata's `clspl2`, an active set that reaches `iteration_limit` passes is continued, and if it then converges and passes the verification, the result is reported as *'bvls fallback'* with a warning; if the method cycles (a repeated free set) or the verification fails, the last feasible point is kept with a warning. A bound-violating estimate is never returned. The outcome is reported in `status.step1` (*'converged'*, *'bvls fallback'* or *'not converged: \<reason\>'*). On convergence (*'converged'* or *'bvls fallback'*), zhat satisfies the KKT conditions of the bounded least-squares problem on `A`_k within tol_g, i.e. it is a minimizer up to this tolerance: the fitted vector `A`_k·zhat is unique, whereas zhat itself is unique only if the free columns have full column rank (the pseudoinverse then takes the minimum-norm free part). The variables in the final working set, i.e. fixed at a bound by the active-set method, are reported in `fixed` (a logical vector over z) and the pass at which each was fixed in `fixed_at` (0 = free). A free variable can also end exactly at a bound (with `C` = I₂, `b` = (2, 1) and bounds (0, 2), x = (2, 1) with no variable fixed), so that binding bounds are best counted from x and the bounds with an explicit tolerance. Bounds require a diagonal (0/1) `Z`, and coordinates excluded by `Z` (Z_jj = 0) must admit 0.

`zhat0` stores the unbounded estimate `A`_k⁺`b`; it is the anchor of Step 2. Without bounds, `zhat0` equals `zhat`.

#### Residual-Sign Refinement (r > 1)

If `r` > 1 and the problem has model rows, Step 1 is repeated with

```text
Q = diag(−sign(e_M)),   e_M = b_M − M x,
```

where the entries of e_M with |e_i| ≤ `tolerance`·max(‖`b`‖₂, ‖`M`x‖₂) are treated as exact zeros, so that rounding noise does not trigger the iteration. The iteration stops when the NRMSE changes by less than `tolerance` (or is *Inf* in two successive iterations, i.e. sd(`b`) = 0), after `r` iterations, or as soon as the number of iterations exceeds `iteration_limit` (i.e. after at most `iteration_limit` + 1 iterations); `r` in the fitted object reports the iterations performed and `r_max` the requested number (see Example 7). `Q` is appended anew by every fit to `A` without `Q` (the stored specification `A_base`).

The signs of the residual slacks do not affect x, because y_res is unrestricted. The refinement acts only if e_M ≠ 0, i.e. when the model rows cannot be fitted exactly together with the constraint rows; in a consistent system, the estimate equals that of `r` = 1. When it acts, the misfit of the model rows is moved into y_res: for `Z` = I and nonzero residuals in all model rows, (x, y) minimizes ‖x‖² + ‖y‖² + ‖`b`_M − `M`x‖² subject to `C`x + `S`y = `b`_C (if these rows are consistent), i.e. the constraint rows are then met exactly and x is a Ridge-type compromise rather than the least-squares fit of `M`. Accordingly, `nrmse` and `residual` then refer to the augmented system (and may be close to 0), whereas `nrmse_partial` and `r2_partial` still measure `b`_M − `M`x.

### Step 2: Convex Correction

If `'final', true` (the default), Step 2 computes, at α = 1 (the only value of mclspl2),

```text
w*  = A_k zhat,   zhat ∈ argmin ‖b − A_k z‖₂   subject to   lb ≤ z ≤ ub   (Step 1)
ρ   = ‖b − w*‖₂
z*  = argmin ‖z − z_a‖₂²   subject to   A_k z = w*,   lb ≤ z ≤ ub
```

with the anchor z_a = `zhat0` (which equals `zhat` without bounds). w* is the fitted vector of the bounded least-squares problem of Step 1: it is unique (the projection of `b` onto the convex set {`A`_k z : lb ≤ z ≤ ub}), equal to `A`_k`A`_k⁺`b` without bounds. Hence ρ (`rho`) is the smallest residual norm within the numerical range of `A` (singular values above the cutoff) under the bounds, and Step 2 "corrects only the correctable deviance": if the system is consistent and unbounded, `A`_k z = w* coincides with `A`z = `b`. Since `A`_k vanishes outside the range of `Z`, those components are free in `A`_k z = w*, so `zhat0`, `zhat` and `z` are projected onto the range of `Z` (the coordinates with `Z`_jj = 0 of a diagonal `Z` are set to exactly 0; the fit is unchanged). Without the projection, Step 2 left them at the accuracy of the solver, multiplied by s_u: with `C` = 10¹²·[1, 1], `b` = 10¹², `Z` = diag(1, 0), 0 ≤ x ≤ (0.5, 1), `'scale', true` and α = 0, the solver noise of 6·10⁻¹³ in v = u/s_u (s_u = 5·10¹¹) gave x₂ = 0.30 and `residual` = 1.97·10¹¹ instead of 5·10¹¹, reported as *'optimal'* (x₂ = 9.8·10⁻¹⁰ in units of 1). `residual` is ‖`b` − `A`z‖₂ with the original `A`; it equals ρ (up to solver accuracy) unless singular values were discarded or Step 2 fell back to zhat.

Properties:

- the program is always feasible, since z_LS satisfies its constraints;
- for α = 1 and `Z` = I, z* is the minimum-norm solution among all (bounded) least-squares solutions, since zᵀ·zhat0 is constant on {z : `A`_k z = w*};
- without active `bounds`/`slack_sign` and with a diagonal `Z`, zhat already satisfies `A`_k z = w* and is the anchor, so z* = zhat (Step 2 returns the anchor without the Newton method, see below, for consistent and inconsistent systems alike); Step 2 changes the estimate only when bounds or signed slacks are present.

If the anchor is feasible, i.e. its bound violation and ‖`A`_k z − w*‖₂ for z = z_a and for z_a clipped to the bounds are ≤ `tolerance`·s_u and ≤ `tolerance`·f, respectively (s_u and f are defined below), the clipped anchor is returned without calling a solver (the clipped anchor must be checked as well: with `C` = [10⁸, 1], `b` = 1 and x₁ = 0, z_a ≈ (10⁻⁸, 10⁻¹⁶) is within the tolerance of the bound, but clipping x₁ to 0 removes 10⁸·10⁻⁸ = 1 from the fit, so the anchor is not used): the objective is 0 there, so z_a is the unique minimizer; `status.final` is then *'optimal'* and `status.solver` *'none (anchor feasible)'*. Step 2 is thus exact without bounds and whenever the bounds do not cut off the anchor. Otherwise, the program is solved exactly by a dual semismooth Newton method (`status.solver` = *'dual Newton (MATLAB)'*): the equality rows are expressed in the orthonormal basis V_k of the row space of `A`_k, the dual function of the bounded projection is maximized by a regularized Newton direction (H + μI)⁻¹F with μ = min(1, ‖F‖/s₀), the exact maximizer of the dual along this direction (a bisection over the breakpoints of the piecewise-linear derivative, with the exact curvature on the final piece), an Armijo test with a gradient fallback, and, if the multipliers stall in floating point, an exact solve on the identified face anchored at zhat. The iteration stops at ‖F‖ ≤ 10⁻¹²·s_u and is accepted up to ‖F‖ ≤ 10⁻⁶·s_u, subject to the verification below; it needs no toolbox and converges also when the solution lies on the bounds. When |z_a| exceeds |z| by about 1/eps, the result is optimal only on its face (a limit of double precision). The solution is verified with the tolerance tol_v = sqrt(`tolerance`)·s_u (≈ 1.2·10⁻⁴·s_u by default), where s_u = ‖zhat‖_∞ (else ‖zhat0‖_∞) is the scale of the unknowns (in u = D⁻¹z with `'scale', true`; 1 if all are 0): the bound violation must be ≤ tol_v, ‖`A`_k z − w*‖₂ ≤ tol_ve = sqrt(`tolerance`)·f (f = min(max(1, ‖`b`‖₂), max(‖`b`‖₂, ‖|`A`_k|·|zhat|‖₂)), the scale of the terms of the equality rows), ‖`A`_k⁺(`A`_k z − w*)‖₂ ≤ tol_v, and the objective of z must not exceed that of zhat by more than sqrt(`tolerance`)·max(f(zhat), `tolerance`·(s_u + s_u²)). Otherwise, z = zhat is returned with a warning stating the reason (`status.final` = *'fallback: \<reason\>'*). The outcome is reported in `status`, together with tol_v and the achieved errors of the returned z (`bound_error`, `eq_error` = ‖`A`_k z − w*‖₂), and the residual of the returned z in `residual`.

Since the Newton method solves the Step 2 program exactly (up to rounding errors), no polish on the active set is applied (`status.polish` = *'n/a'*), and the solutions of mclspl2 and pyclsp at α = 1 agree to rounding errors (see [MATLAB-Specific Differences](#matlab-specific-differences)).

mclspl2 accepts only α = 1 (`'alpha'` empty or 1; other values raise an `mclspl2:input` error): z* is then unique and, for `Z` = I, the minimum-norm (bounded) least-squares solution, which needs no tuning. The Lasso (α = 0), the Elastic Net (0 < α < 1) and the cross-validation of α need a convex solver: use [mclsp](https://github.com/econcz/mclsp) (Optimization Toolbox), [CLSP.jl](https://github.com/econcz/CLSP.jl), pyclsp or rclsp.

### Diagnostics

- **Condition numbers:** `kappaC` = κ(C_canon), where C_canon = [`C` `S` 0] are the constraint rows of `A`; `kappaB` = κ(`A`·C_canon⁺); `kappaA` = κ(`A`). κ = σ_max / σ_min over the singular values σ > `cond_tolerance`·σ_max (default 1e-14), which keeps the results reproducible across platforms.
- **Goodness of fit:** NRMSE = ‖`b` − `A`z‖₂ / (√N·sd(`b`)), where N is the number of rows of `A`, with the population standard deviation; `nrmse_partial` and `r2_partial` = 1 − ‖`b`_M − `M`x‖² / ‖`b`_M − mean(`b`_M)‖² use the model rows only. A zero standard deviation yields `Inf` (NRMSE) or `NaN` (R²); both are `NaN` without model rows.
- **RMSA and correlogram:** the total root mean square alignment of the constraint rows c_i of C_canon, RMSA = sqrt(2 / (k(k−1)) · Σ_{i<j} cos²(c_i, c_j)), and the row-wise RMSA_i = sqrt(1 / (k−1) · Σ_{j≠i} cos²(c_i, c_j)). `clspl2_corr` deletes each constraint row in turn, refits the model with the fitted settings, and reports the changes of κ, NRMSE and the norms of zhat, z and x (k refits, which can be slow for many constraint rows). Refits whose Step 1 did not converge or whose Step 2 fell back to zhat are counted (`failures` in the result) and reported by one summary warning (count and reasons) after the loop; the same applies to the refits of `clspl2_ttest(model, 'simulate', true)`.
- **t-test:** `clspl2_ttest` builds a sample of `sample_size` NRMSE values under H₀ and runs a one-sample t-test of H₀: *mean of the sampled NRMSE = observed NRMSE*, t = (NRMSE − mean) / (sd/√N), df = N − 1. The bootstrap (default) resamples the fitted residuals with replacement; their expected sum of squares equals the observed one, so the null mean is close to the observed NRMSE by construction, and the test is a check of the resampling variability rather than a goodness-of-fit test. The simulation (`'simulate', true`) replaces `b` (or only `b`_M, with `'partial', true`) by draws from a standard normal, uniform or Laplace distribution (or a user-supplied function) and re-estimates the model with the fitted settings; it tests whether the observed NRMSE equals the mean NRMSE obtained when the right-hand side is pure noise. The test compares the observed value with the mean of the simulated values, not with their spread, i.e. it does not locate the observed value within the null sample. A larger `sample_size` increases the power of the test for a fixed nonzero difference between the observed value and the null mean; the p-values of finite samples need not decrease monotonically with `sample_size`, and they do not tend to zero if the difference is zero. The p-values are therefore descriptive: the denominator sd/√N is the Monte Carlo standard error of the sampled mean, which shrinks as `sample_size` grows, so that any nonzero difference becomes significant with enough draws; they measure the precision of the resampling given the fitted data, not the goodness of fit, and the diagnostic intervals (`z_lower`, `z_upper`) have no demonstrated coverage.
- **Sensitivity bands:** z ∓ |z|·κ(`A`)·‖`b` − `A`z‖₂ / ‖`b`‖₂ (and the corresponding parts for x and y). They are a heuristic, condition-weighted measure of sensitivity: they have zero width for exact fits or zero components, are unbounded (`-Inf`, `Inf`) for `b` = 0 (previously `NaN` = 0·`Inf`), and imply no statistical coverage.

## Examples

Each example below is self-contained; the output shown was produced by running it with mclspl2 1.0.0 (MATLAB R2026b, macOS arm64). Examples 2, 4, 7–9 and 11 use no random data and reproduce the output of the corresponding pyclsp examples (2, 4, 8, 9, 10 and 12; pyclsp's Example 6, the cross-validation of α, has no counterpart at α = 1); the random data of the others are drawn with MATLAB's `rng` and `randn`, so they differ from those of pyclsp, rclsp and CLSP.jl.

### 1. Quick Example: CMLS (RP)

```matlab
% CMLS (RP), based on known stationary points and curvature signs of y = D*x + e, x to be estimated

rng(123456789);

% sample (dataset): a cubic trend on an ordered grid
k      = 100;                                       % number of observations in D
c      = 3;                                         % known value f(1), the sum of coefficients
t      = linspace(-1, 1, k)';                       % ordered grid, t_1 < ... < t_k
D      = [ones(k, 1), t, t.^2, t.^3];               % D = [1, t, t^2, t^3]
b_true = [2; -3; 0; 4];                             % f(t) = 2 - 3t + 4t^3
t_s    = [-0.5; 0.5];                               % known stationary points, f'(t_s) = 0
y      = D * b_true + 0.5 * randn(k, 1);            % y_t = D*b_true + e_t, e ~ N(0, 0.5^2)

% model
b      = [c; zeros(k, 1); zeros(2, 1); y];          % c, zeros (curvature rows and
                                                    % stationary points), values of y_t
C      = [ones(1, 4);                               % a row of ones, f(1)
          zeros(k, 2), 2 * ones(k, 1), 6 * t;       % the 2nd derivatives f''(t_i)
          zeros(2, 1), ones(2, 1), 2 * t_s, 3 * t_s.^2];  % the 1st derivatives f'(t_s)
S      = [zeros(1, k);                              % a zero vector
          diag(-sign(t));                           % S_ii = +1: f''(t_i) <= 0 (t_i < 0),
                                                    % S_ii = -1: f''(t_i) >= 0 (t_i > 0)
          zeros(2, k)];                             % a zero matrix
model  = clspl2('problem', 'cmls', 'b', b, 'C', C, 'S', S, 'M', D, ...
              'r', 1, ...                           % a solution without refinement
              'slack_sign', true);                  % s >= 0: the curvature rows are inequalities

% results
x      = model.x(:);
fprintf('true beta (x_M):    %s\n', mat2str(b_true', 4));
fprintf('beta hat (x_M hat): %s\n', mat2str(round(x', 4)));
fprintf('f(1) = sum of beta hat (c = 3 in the first row of C): %.4f\n', sum(x));
fprintf('f''(t_s) at t_s = -0.5, 0.5: %s\n', mat2str(round((C(end-1:end, :) * x)', 4)));
fprintf('share of points with the known sign of f''''(t_i): %.4f\n', ...
        mean(sign(C(2:k+1, :) * x) == sign(t)));
clspl2_summary(model)

[res, model] = clspl2_ttest(model, 'sample_size', 30, 'seed', 123456789, 'partial', true);
fprintf('bootstrap, NRMSE_partial: nrmse = %.4f, mean_null = %.4f, p_two_sided = %.4g\n', ...
        res.nrmse, res.mean_null, res.p_two_sided);
```

Output:

```text
true beta (x_M):    [2 -3 0 4]
beta hat (x_M hat): [2.0406 -3.1879 -0.0964 4.1706]
f(1) = sum of beta hat (c = 3 in the first row of C): 2.9270
f'(t_s) at t_s = -0.5, 0.5: [0.0364 -0.1563]
share of points with the known sign of f''(t_i): 1.0000
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                     none
  Slack sign (S >= 0):            true
  Column scaling:                false
  Fixed variables:                   0

Numerical Stability:
  kappaC:                     497.9235
  kappaB:                      13.3661
  kappaA:                     767.1142
  rank:                            104

Goodness of Fit:
  r2_partial:                   0.6906
  nrmse:                        0.2949
  nrmse_partial:                0.5562
  z_lower:        min=-4338.1654  max=  -10.3298  mean=-2106.3933  sd= 1284.2204
  z_upper:        min=   10.4499  max= 4388.5981  mean= 2130.7538  sd= 1299.3071
  x_lower:        min= -717.5017  max=  -16.7703  mean= -410.0361  sd=  302.0100
  x_upper:        min=   16.5776  max=  725.8429  mean=  411.4996  sd=  303.7005
  y_lower:        min=-4338.1654  max=  -10.3298  mean=-2174.2476  sd= 1261.8141
  y_upper:        min=   10.4499  max= 4388.5981  mean= 2199.5240  sd= 1276.4832
bootstrap, NRMSE_partial: nrmse = 0.5562, mean_null = 0.5600, p_two_sided = 0.5912
```

The model rows are the 100 observations; the constraint rows carry the prior information: f(1) = 3 (the row of ones), the signs of the curvature f''(t_i) (negative for t_i < 0, positive for t_i > 0) and the stationary points f'(±0.5) = 0. Like all rows of `A`, the constraint rows are fitted in least squares together with the observations rather than imposed (f(1) = 2.9270, f'(t_s) = (0.0364, −0.1563)). With `'slack_sign', true`, the curvature rows are inequalities: a row whose sign holds is free, since its slack takes up the gap, and a violated row becomes a least-squares row with its slack fixed at 0 (here, all points have the known sign, so no slack is fixed). Without `slack_sign`, the slacks are free, and the curvature rows have no effect (Example 3).

### 2. AP (TM) with Non-Negativity Bounds

```matlab
% AP (TM), based on known row and column sums of X (3 x 3), X to be estimated

% model
m       = 3; p = 3;                                 % dimensions of X
b       = [1 10 10, ...                             % row sums
           1 10 10];                                % column sums
model_u = clspl2('problem', 'ap', 'b', b, 'm', m, 'p', p);     % x unbounded
model_b = clspl2('problem', 'ap', 'b', b, 'm', m, 'p', p, ...
                'bounds', [0 Inf]);                 % x >= 0

% results
disp('X hat (unbounded):');
disp(round(model_u.x, 4));
disp('X hat (''bounds'', [0 Inf]):');
disp(round(model_b.x, 4));
fprintf('fixed components of z: %s at pass %s\n', mat2str(find(model_b.fixed)'), ...
        mat2str(model_b.fixed_at(model_b.fixed)'));
fprintf('row sums:    %s\n', mat2str(round(sum(model_b.x, 2)', 4)));
fprintf('column sums: %s\n', mat2str(round(sum(model_b.x, 1), 4)));
fprintf('residual:    %.6f\n', model_b.residual);
```

Output:

```text
X hat (unbounded):
   -1.6667    1.3333    1.3333
    1.3333    4.3333    4.3333
    1.3333    4.3333    4.3333

X hat ('bounds', [0 Inf]):
         0    0.5000    0.5000
    0.5000    4.7500    4.7500
    0.5000    4.7500    4.7500

fixed components of z: 1 at pass 1
row sums:    [1 10 10]
column sums: [1 10 10]
residual:    0.000000
```

Without bounds, the minimum-norm estimate contains a negative cell (x(1, 1) = −1.6667). With `'bounds', [0 Inf]`, x(1, 1) (component 1 of z) is fixed at 0 in the first pass of Step 1 and the remaining cells are re-estimated, so that the estimate is non-negative and reproduces the row and column sums [1, 10, 10] exactly. Step 2 (α = 1) returns the same matrix here, which is the minimum-norm non-negative solution of the row and column sums.

### 3. Inequality Constraints via `'S'` and `'slack_sign'`

```matlab
% CMLS (RP) with an inequality restriction beta_1 + beta_2 <= 1 encoded in S

rng(1);

% sample (dataset)
k      = 50;                                        % number of observations
D      = [ones(k, 1), randn(k, 1)];                 % constant, regressor ~ N(0,1)
b_true = [0.8; 0.6];                                % beta_1 + beta_2 = 1.4
y      = D * b_true + 0.1 * randn(k, 1);

% model: beta_1 + beta_2 + s = 1, where S_11 = +1 encodes <= if s >= 0
C      = [1 1];
S      = 1;
cases  = {'free slack     ', 1, false; 's >= 0         ', 1, true; ...
          's >= 0, row x1e3', 1e3, true};
for q = 1:size(cases, 1)
    w     = cases{q, 2};
    model = clspl2('problem', 'cmls', 'C', w * C, 'S', w * S, 'M', D, ...
                 'b', [w; y], 'slack_sign', cases{q, 3});
    fprintf('%s: beta hat = %s, sum = %.4f, s = %.4f, kappaA = %.1f\n', cases{q, 1}, ...
            mat2str(round(model.x(:)', 4)), sum(model.x(:)), model.y(1), model.kappaA);
end
```

Output:

```text
free slack     : beta hat = [0.7934 0.5734], sum = 1.3668, s = -0.3668, kappaA = 7.4
s >= 0         : beta hat = [0.786 0.5662], sum = 1.3522, s = 0.0000, kappaA = 7.4
s >= 0, row x1e3: beta hat = [0.6081 0.3919], sum = 1.0000, s = 0.0000, kappaA = 431.0
```

With a free slack, the inequality row is absorbed by s and has no effect: the estimate equals ordinary least squares, and s < 0 means that the row is satisfied as "≥". With `'slack_sign', true`, s is fixed at 0, and the row becomes an equality least-squares row on its violated side, which pulls the sum toward 1 but is traded off against the 50 model rows. Scaling the row by a large weight makes it nearly binding (sum ≈ 1), at the cost of a larger κ(`A`): a penalty approach, not a hard constraint.

### 4. Step 2: ρ, Residual and Status

```matlab
% AP (TM) with inconsistent totals (row sums: 21, column sums: 22) and x >= 0

b      = [1; 10; 10;                                % row sums
          1; 10; 11];                               % column sums
model  = clspl2('problem', 'ap', 'b', b, 'm', 3, 'p', 3, 'bounds', [0 Inf]);
st     = model.status;
fprintf('step1 = %s, final = %s, solver = %s, bound_error <= tol_v: %d\n', ...
        st.step1, st.final, st.solver, st.bound_error <= st.tol_v);
fprintf('rho = %.4f, residual = %.4f\n', model.rho, model.residual);
disp(round(model.x, 4))
disp('anchor zhat0 (unbounded Step 1 estimate):')
disp(round(reshape(model.zhat0(1:9), 3, 3)', 4))
```

Output:

```text
step1 = converged, final = optimal, solver = dual Newton (MATLAB), bound_error <= tol_v: 1
rho = 0.4082, residual = 0.4082
         0    0.4167    0.7500
    0.4167    4.7083    5.0417
    0.4167    4.7083    5.0417

anchor zhat0 (unbounded Step 1 estimate):
   -1.7222    1.2778    1.6111
    1.2778    4.2778    4.6111
    1.2778    4.2778    4.6111
```

The row sums (21) and the column sums (22) cannot both be met, so the smallest achievable residual under x ≥ 0 is ρ = 0.4082 (`residual` = `rho`). Step 2 (α = 1) selects, among the equally well-fitting non-negative solutions, the one closest to the unbounded anchor `zhat0` in the L2 norm; it is solved exactly by the dual Newton method (`status.solver`) and agrees with pyclsp, rclsp and mclsp.

### 5. Diagnostics: `clspl2_summary`, `clspl2_corr`, `clspl2_ttest`

```matlab
% CMLS (RP) with three linear restrictions on beta, followed by diagnostics

rng(42);

% sample (dataset)
k      = 40;                                        % number of observations
D      = [ones(k, 1), randn(k, 2)];                 % constant, regressors ~ N(0,1)
b_true = [1; 0.7; 0.3];
y      = D * b_true + 0.5 * randn(k, 1);

% model
C      = [0 1 1                                     % beta_2 + beta_3 = 1
          1 1 0                                     % beta_1 + beta_2 = 1.7
          1 1 1];                                   % beta_1 + beta_2 + beta_3 = 2
model  = clspl2('problem', 'cmls', 'C', C, 'M', D, 'b', [1; 1.7; 2; y]);

% results
fprintf('beta hat:     %s\n', mat2str(round(model.x(:)', 4)));
fprintf('C * beta hat: %s\n', mat2str(round((C * model.x(:))', 4)));

[cr, model] = clspl2_corr(model);                     % one refit per C row
disp('Correlogram:')
for name = fieldnames(cr)'
    fprintf('  %-13s %s\n', name{1}, mat2str(round(cr.(name{1})(:)', 4)));
end
[cr, model] = clspl2_corr(model, 'threshold', 0.7);
fprintf('rows with RMSA_i >= 0.7: %s\n', mat2str(cr.constraint(:)'));

clspl2_summary(model)                                 % includes RMSA after clspl2_corr

cases  = {'bootstrap, NRMSE         ', {}; ...
          'bootstrap, NRMSE_partial ', {'partial', true}; ...
          'simulation, NRMSE_partial', {'partial', true, 'simulate', true}; ...
          'simulation (uniform)     ', {'partial', true, 'simulate', true, ...
                                        'distribution', 'uniform'}; ...
          'simulation (Laplace)     ', {'partial', true, 'simulate', true, ...
                                        'distribution', 'laplace'}};
for q = 1:size(cases, 1)
    res = clspl2_ttest(model, 'sample_size', 50, 'seed', 42, cases{q, 2}{:});
    fprintf('%s: nrmse = %.4f, mean_null = %.4f, p_two_sided = %.4g\n', ...
            cases{q, 1}, res.nrmse, res.mean_null, res.p_two_sided);
end
```

Output:

```text
beta hat:     [0.9469 0.7504 0.4401]
C * beta hat: [1.1905 1.6972 2.1373]
Correlogram:
  constraint    [1 2 3]
  rmsa_i        [0.677 0.677 0.8165]
  rmsa_dkappaC  [-2.6029 -2.6029 -4.0964]
  rmsa_dkappaB  [-1.73 -1.9699 -3.0864]
  rmsa_dkappaA  [-0.0199 0.0095 -0.0238]
  rmsa_dnrmse   [-0.0009 0.0023 0.0043]
  rmsa_dzhat    [0.0032 -0.0001 0.0048]
  rmsa_dz       [0.0032 -0.0001 0.0048]
  rmsa_dx       [0.0032 -0.0001 0.0048]
  rmsa          0.7265
  failures      0
rows with RMSA_i >= 0.7: 3
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                     none
  Slack sign (S >= 0):           false
  Column scaling:                false
  Fixed variables:                   0

Numerical Stability:
  kappaC:                       5.8284
  kappaB:                       4.7967
  kappaA:                       1.3396
  rank:                              3
  rmsa:                         0.7265
  i:              min=    0.6770  max=    0.8165  mean=    0.7235  sd=    0.0805
  dkappaC:        min=   -4.0964  max=   -2.6029  mean=   -3.1007  sd=    0.8622
  dkappaB:        min=   -3.0864  max=   -1.7300  mean=   -2.2621  sd=    0.7239
  dkappaA:        min=   -0.0238  max=    0.0095  mean=   -0.0114  sd=    0.0182
  dnrmse:         min=   -0.0009  max=    0.0043  mean=    0.0019  sd=    0.0026
  dzhat:          min=   -0.0001  max=    0.0048  mean=    0.0026  sd=    0.0025
  dz:             min=   -0.0001  max=    0.0048  mean=    0.0026  sd=    0.0025
  dx:             min=   -0.0001  max=    0.0048  mean=    0.0026  sd=    0.0025

Goodness of Fit:
  r2_partial:                   0.8078
  nrmse:                        0.4324
  nrmse_partial:                0.4384
  z_lower:        min=    0.2545  max=    0.5474  mean=    0.4119  sd=    0.1477
  z_upper:        min=    0.6258  max=    1.3463  mean=    1.0130  sd=    0.3633
  x_lower:        min=    0.2545  max=    0.5474  mean=    0.4119  sd=    0.1477
  x_upper:        min=    0.6258  max=    1.3463  mean=    1.0130  sd=    0.3633
  y_lower:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  y_upper:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
bootstrap, NRMSE         : nrmse = 0.4324, mean_null = 0.4271, p_two_sided = 0.4584
bootstrap, NRMSE_partial : nrmse = 0.4384, mean_null = 0.4341, p_two_sided = 0.4981
simulation, NRMSE_partial: nrmse = 0.4384, mean_null = 0.9474, p_two_sided = 6.57e-25
simulation (uniform)     : nrmse = 0.4384, mean_null = 0.9972, p_two_sided = 5.474e-65
simulation (Laplace)     : nrmse = 0.4384, mean_null = 0.9798, p_two_sided = 1.476e-68
```

The constraint rows are least-squares rows, so the estimate does not satisfy the restrictions exactly (`C * beta hat`). `clspl2_corr` refits the model without each constraint row in turn, returns the correlogram with the total RMSA, and adds the RMSA block to `clspl2_summary`; `'threshold', 0.7` limits the output to the rows with RMSA_i ≥ 0.7. The bootstrap t-tests have null means close to the observed values by construction; the simulated tests compare the observed NRMSE_partial with the one obtained when `b`_M is noise (by default, N(0, 1); `'distribution', 'uniform'`: U(−1, 1); `'laplace'`: the standard Laplace distribution).

### 6. Subspace Restriction with `'Z'`

```matlab
% Linear regression with 4 regressors, the 4th coefficient excluded by a diagonal Z

rng(3);

% sample (dataset)
k       = 30;                                       % number of observations
D       = [ones(k, 1), randn(k, 3)];                % constant, regressors ~ N(0,1)
y       = D * [1; 0.5; -0.5; 0] + 0.2 * randn(k, 1);

% model: M = D only (a general problem without C rows)
Z       = diag([1 1 1 0]);                          % Z_44 = 0 excludes x_4
model_I = clspl2('M', D, 'b', y);                     % Z = I (Moore-Penrose)
model_Z = clspl2('M', D, 'b', y, 'Z', Z);             % Bott-Duffin
ols     = D(:, 1:3) \ y;                            % OLS without the 4th column

% results
labels  = {'Z = I               ', 'Z = diag(1, 1, 1, 0)'};
models  = {model_I, model_Z};
for q = 1:2
    s = clspl2_summary(models{q});
    fprintf('%s: x = %s, rank = %d, residual = %.4f, inverse = %s\n', labels{q}, ...
            mat2str(round(models{q}.x(:)', 4)), models{q}.rank, models{q}.residual, s.inverse);
end
fprintf('OLS on columns 1-3  : x = %s\n', mat2str(round(ols', 4)));
```

Output:

```text
Z = I               : x = [1.0239 0.6207 -0.5245 -0.0288], rank = 4, residual = 1.0352, inverse = Moore-Penrose
Z = diag(1, 1, 1, 0): x = [1.0282 0.6171 -0.5206 0], rank = 3, residual = 1.0473, inverse = Bott-Duffin
OLS on columns 1-3  : x = [1.0282 0.6171 -0.5206]
```

A diagonal `Z` with `Z`_jj = 0 excludes component j of z from the estimation: x_4 is exactly 0, the effective rank drops from 4 to 3, and the other coefficients equal the ordinary least-squares estimate without the fourth column.

### 7. Residual-Sign Refinement (`'r'` > 1)

```matlab
% General problem: the constraint row x_1 + x_2 = 1 conflicts with the model rows x_1 = 1, x_2 = 2

C      = [1 1];                                     % x_1 + x_2 = 1
M      = eye(2);                                    % x_1 = 1, x_2 = 2
b      = [1; 1; 2];
for r = [1, 3, 10]
    model = clspl2('C', C, 'M', M, 'b', b, 'r', r);
    fprintf('r = %-2d: iterations = %d, x = %s, y_res = %s, C*x = %.4f\n', r, model.r, ...
            mat2str(round(model.x(:)', 4)), mat2str(round(model.y(:)', 4)), C * model.x(:));
    fprintf('        nrmse = %.4f, nrmse_partial = %.4f, step1 = %s\n', ...
            model.nrmse, model.nrmse_partial, model.status.step1);
end
```

Output:

```text
r = 1 : iterations = 1, x = [0.3333 1.3333], y_res = zeros(1,0), C*x = 1.6667
        nrmse = 1.4142, nrmse_partial = 1.3333, step1 = converged
r = 3 : iterations = 3, x = [0.25 0.75], y_res = [-0.75 -1.25], C*x = 1.0000
        nrmse = 0.0000, nrmse_partial = 2.0616, step1 = converged
r = 10: iterations = 3, x = [0.25 0.75], y_res = [-0.75 -1.25], C*x = 1.0000
        nrmse = 0.0000, nrmse_partial = 2.0616, step1 = converged
```

With `r` = 1, all three rows are fitted in least squares, and the constraint row is not met (`C*x` = 1.6667). With `r` > 1, the residual slacks `Q` absorb the misfit of the model rows: the constraint row is met exactly, `nrmse` of the augmented system is 0, and `nrmse_partial` of the model rows increases. The iteration stops after 3 iterations, when the NRMSE no longer changes, also for `r` = 10 (`model.r`).

### 8. Truncation of Small Singular Values: `'rcond'`

```matlab
% General problem with two nearly collinear constraint rows (singular values ~ 2 and 5e-7)

C      = [1 1
          1 1 + 1e-6];
b      = [2; 2.001];
cases  = {'default', false; '1e-4   ', 1e-4};      % cutoff sqrt(max(size(A))*eps), 1e-4*sigma_max
for q = 1:2
    model = clspl2('C', C, 'b', b, 'rcond', cases{q, 2});
    fprintf('rcond = %s: rank = %d, sv_discarded = %s, x = %s\n', cases{q, 1}, model.rank, ...
            mat2str(model.sv_discarded(:)', 6), mat2str(round(model.x(:)', 4)));
    fprintf('  rho = %.6f, residual = %.6f, kappaA = %.4g\n', ...
            model.rho, model.residual, model.kappaA);
end
```

Output:

```text
rcond = default: rank = 2, sv_discarded = zeros(1,0), x = [-998 1000]
  rho = 0.000000, residual = 0.000000, kappaA = 4e+06
rcond = 1e-4   : rank = 1, sv_discarded = 5e-07, x = [1.0002 1.0003]
  rho = 0.000706, residual = 0.000706, kappaA = 4e+06
```

With the default cutoff, the small singular value 5·10⁻⁷ is kept, and the exact solution x = (−998, 1000) of the nearly singular system is returned (ρ = 0). With `'rcond', 1e-4`, the singular value is discarded (`rank` = 1, `sv_discarded`), and x ≈ (1, 1) is the minimum-norm solution of the truncated system, with ρ = 0.000706 > 0. `kappaA` is computed from `A` itself and is not affected by `rcond`.

### 9. AP (TM) with Grouped Totals and a Zero Diagonal

```matlab
% AP (TM) 4x4 with grouped totals: sums of row pairs (i = 2) and column pairs (j = 2)

b      = [10; 20;                                   % sums of rows 1-2 and 3-4
          12; 20];                                  % sums of columns 1-2 and 3-4
model  = clspl2('problem', 'ap', 'm', 4, 'p', 4, 'i', 2, 'j', 2, 'b', b);
fprintf('C rows x columns: %s\n', mat2str(model.C_idx));
disp('X hat (grouped totals, unbounded):')
disp(round(model.x, 4))

% AP (TM) 3x3 with x >= 0: a zero diagonal as soft model rows vs. exact zeros via bounds
b       = [10; 1; 1;                                % row sums
           10; 1; 1];                               % column sums
model_s = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'b', b, 'bounds', [0 Inf], ...
               'zero_diagonal', true);              % soft x_kk = 0
lohi    = repmat([0 Inf], 9, 1);
lohi([1 5 9], 2) = 0;                               % exact x_kk = 0
model_h = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'b', b, 'bounds', lohi);
labels  = {'zero_diagonal = true', 'bounds lo = hi = 0  '};
models  = {model_s, model_h};
for q = 1:2
    fprintf('%s:\n', labels{q});
    disp(round(models{q}.x, 4))
    fprintf('  row sums: %s column sums: %s\n', mat2str(round(sum(models{q}.x, 2)', 4)), ...
            mat2str(round(sum(models{q}.x, 1), 4)));
end
```

Output:

```text
C rows x columns: [4 16]
X hat (grouped totals, unbounded):
    0.8125    0.8125    1.8125    1.8125
    0.8125    0.8125    1.8125    1.8125
    2.0625    2.0625    3.0625    3.0625
    2.0625    2.0625    3.0625    3.0625

zero_diagonal = true:
    3.2000    2.6000    2.6000
    2.6000         0         0
    2.6000         0         0

  row sums: [8.4 2.6 2.6] column sums: [8.4 2.6 2.6]
bounds lo = hi = 0  :
         0    3.6667    3.6667
    3.6667         0         0
    3.6667         0         0

  row sums: [7.3333 3.6667 3.6667] column sums: [7.3333 3.6667 3.6667]
```

With `i` = `j` = 2, `C` consists of two row-pair sums and two column-pair sums (4 rows for 16 cells); the inconsistent totals (30 vs. 32) are fitted in least squares. In the 3 × 3 problem, `'zero_diagonal', true` adds the rows x_kk = 0 as model rows, which are traded off against the totals (x_11 = 3.2); exact zeros require bounds with lo = hi = 0 on the diagonal cells.

### 10. Reading the Results

```matlab
% CMLS (RP) with non-negative coefficients and a (soft) sum of 1, followed by the results

rng(11);

% sample (dataset)
k       = 25;                                       % number of observations
D       = randn(k, 3);                              % regressors ~ N(0,1)
y       = D * [0.7; 0.4; -0.1] + 0.1 * randn(k, 1);

% model
model   = clspl2('problem', 'cmls', 'C', ones(1, 3), 'M', D, ...
               'b', [1; y], 'bounds', [0 Inf]);

% results
fprintf('x     : %s\n', mat2str(round(model.x(:)', 4)));      % final estimate (x part of z)
fprintf('zhat  : %s\n', mat2str(round(model.zhat(:)', 4)));   % Step 1 (bounded)
fprintf('zhat0 : %s\n', mat2str(round(model.zhat0(:)', 4)));  % Step 1 (unbounded), the anchor
fprintf('fixed : %s at pass %s\n', mat2str(find(model.fixed)'), ... % components of z at a bound
        mat2str(model.fixed_at(model.fixed)'));
fprintf('rho = %.4f, residual = %.4f, rank = %d of %d\n', ...
        model.rho, model.residual, model.rank, size(model.A, 2));
for key = {'step1', 'rho', 'final', 'solver', 'polish', ...
            'tol_v', 'kkt_error', 'bound_error', 'eq_error'}
    val = model.status.(key{1});
    if isempty(val),       s = '[]';
    elseif ischar(val),    s = val;
    elseif islogical(val), s = mat2str(val);
    else,                  s = sprintf('%.1e', val);
    end
    fprintf('  %-12s %s\n', key{1}, s);
end
```

Output:

```text
x     : [0.6893 0.3795 0]
zhat  : [0.6893 0.3795 0]
zhat0 : [0.6974 0.3939 -0.0838]
fixed : 3 at pass 1
rho = 0.5453, residual = 0.5453, rank = 3 of 3
  step1        converged
  rho          bvls
  final        optimal
  solver       dual Newton (MATLAB)
  polish       n/a
  tol_v        8.4e-05
  kkt_error    1.8e-14
  bound_error  0.0e+00
  eq_error     3.4e-16
```

| Field | Meaning |
|---|---|
| `x` | final estimate of the unknowns, the first n components of `z` (an `m` × `p` matrix for AP (TM) problems); the slacks are in `y` |
| `zhat` | Step 1 estimate; with `bounds` or `slack_sign`, a bounded least-squares minimizer on `A`_k (here equal to `x`: with full column rank, the bounded least-squares minimizer is unique, so Step 2 has no other solution to choose) |
| `zhat0` | unbounded Step 1 estimate `A`_k⁺`b`, the anchor of Step 2 (here, it violates the bound: −0.0838) |
| `fixed`, `fixed_at` | components of z in the final working set of Step 1 (fixed at a bound; a free component can also end at a bound) (a logical vector), and the pass at which they were fixed (0 = free) |
| `rho` | ‖`b` − w*‖₂, the smallest residual within the numerical range of `A` under the bounds (`NaN` if `'final', false`) |
| `residual` | ‖`b` − `A`z‖₂ of the returned z with the original `A` (equal to `rho` unless singular values were discarded or Step 2 fell back to zhat) |
| `rank` | effective rank of `A`·`Z` (the rank of `A`_k), out of the number of columns of `A` |
| `status.step1` | *'converged'*, *'bvls fallback'* (not used by mclspl2, which has no fallback solver) or *'not converged: \<reason\>'* (the last feasible point was kept) |
| `status.rho` | source of w*: *'pinv'* (no bounds), *'bvls'* (bounds) or *'skipped'* (`'final', false`) |
| `status.final` | status of Step 2 (*'optimal'* for a verified dual Newton solution or a feasible anchor), *'fallback: \<reason\>'* (z = zhat) or *'skipped'* |
| `status.solver` | Step 2 solver actually used (*'dual Newton (MATLAB)'*; *'none (anchor feasible)'* if the feasible anchor was returned without a solver, *'none (no equality rows)'* if the canonical system has no rows or no columns, so that the anchor clipped to the bounds is the exact minimizer) |
| `status.polish` | *'n/a'*: the dual Newton method solves Step 2 exactly (on its identified face), so no polish is applied (empty if Step 2 is skipped) |
| `status.tol_v` | bound and solution-space tolerance sqrt(`tolerance`)·s_u of Step 2 (s_u: the scale of the unknowns, see [Step 2](#step-2-convex-correction)); `eq_error` is verified against tol_ve = sqrt(`tolerance`)·f instead, which is not stored |
| `status.kkt_error` | largest column-weighted KKT violation of zhat on `A`_k (at most tol_g on convergence; see Step 1) |
| `status.scale` | whether the columns were scaled (`'scale', true`; `kkt_error` and `eq_error` are then computed in u = D⁻¹z) |
| `status.bound_error`, `status.eq_error` | largest bound violation of the returned z, and ‖`A`_k z − w*‖₂ |

Values at the level of rounding errors (`kkt_error`, `eq_error`) differ across platforms. A fit is usable as intended if `status.step1` is *'converged'* or *'bvls fallback'* and `status.final` does not start with *'fallback'*; this is the check applied to the refits of `clspl2_corr`, `clspl2_ttest(model, 'simulate', true)` and `clsp_cv_alpha`.

### 11. Column Scaling: `'scale'`

```matlab
% General problem: one budget row whose columns differ in magnitude by a factor of 1000

C      = [1000 1];                                  % 1000*x_1 + x_2 = 1000
b      = 1000;                                      % (two goods priced 1000 and 1)
for sc = [false, true]
    model = clspl2('C', C, 'b', b, 'scale', sc);
    x     = model.x(:)';
    fprintf('scale = %d: x = %s, C_j*x_j = %s, residual = %.1e, status.scale = %d\n', ...
            sc, mat2str(round(x, 6)), mat2str(round(C .* x, 4)), model.residual, ...
            model.status.scale);
end

% with bounds: at most 300 units of good 2
for sc = [false, true]
    model = clspl2('C', C, 'b', b, 'bounds', [0 Inf; 0 300], 'scale', sc);
    x     = model.x(:)';
    fprintf('scale = %d, 0 <= x_2 <= 300: x = %s, C_j*x_j = %s, final = %s\n', ...
            sc, mat2str(round(x, 6)), mat2str(round(C .* x, 4)), model.status.final);
end
```

Output:

```text
scale = 0: x = [0.999999 0.001], C_j*x_j = [999.999 0.001], residual = 1.1e-13, status.scale = 0
scale = 1: x = [0.5 500], C_j*x_j = [500 500], residual = 4.5e-13, status.scale = 1
scale = 0, 0 <= x_2 <= 300: x = [0.999999 0.001], C_j*x_j = [999.999 0.001], final = optimal
scale = 1, 0 <= x_2 <= 300: x = [0.7 300], C_j*x_j = [700 300], final = optimal
```

Both estimates fit the row exactly; they differ in which of the many exact solutions is chosen. The minimum-norm solution uses almost only the column with the large coefficient, since a small x_1 already contributes a lot to the row. With `'scale', true`, the columns of `A`·`Z` are equilibrated to unit norm and the minimum norm is taken in the scaled variables, so that the two goods contribute equally (500 each); the bounds are rescaled with the columns and enforced exactly (x_2 ≤ 300: 700 and 300). Scaling changes the estimate only where the problem leaves a choice, and it requires a diagonal (0/1) `Z`.

## User Reference

For comprehensive information on the estimator's capabilities, advanced configuration options, and implementation details, please refer to the help texts (`help clspl2`, `help clspl2_solve`, `help clspl2_corr`, `help clspl2_ttest`, `help clspl2_summary`), which contain complete descriptions of the functions, their options, expected input formats and output structures.

To ensure cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance` times the largest singular value.

### Estimator: `clspl2` and `clspl2_solve`

```matlab
model = clspl2('problem', '', 'C', [], 'S', [], 'M', [], 'b', B, 'm', [], 'p', [], ...
             'i', 1, 'j', 1, 'zero_diagonal', false, 'r', 1, 'Z', [], 'rcond', [], ...
             'tolerance', [], 'iteration_limit', [], 'final', [], 'alpha', [], ...
             'cond_tolerance', [], 'bounds', [], 'slack_sign', [], 'scale', [])
model = clspl2_solve(model, 'Name', Value, ...)
```

`clspl2` solves the Convex Least Squares Programming (CLSP) problem and returns the fitted model as a struct; `clspl2_solve` refits an existing model with the same options. The options are name-value pairs and correspond by name to the arguments of `CLSP().solve()` in pyclsp and of `clsp()` in rclsp; `[]` keeps the default (or, in `clspl2_solve`, the stored value).

This function performs a two-step estimation:<br>
(1) a pseudoinverse-based solution using either the Moore–Penrose or Bott–Duffin inverse, optionally iterated for refinement and, if `'bounds'` or `'slack_sign'` are set, computed by bounded-variable least squares;<br>
(2) a convex-programming correction using Ridge regularization at α = 1 (if enabled), solved exactly by a dual semismooth Newton method without toolboxes.

Please note that the rows of `C` are least-squares rows (soft), like the rows of `M`: in an inconsistent system, the fit of the `C` rows is traded off against the fit of the `M` rows. Only `'bounds'` and the sign of the `S` slacks (`'slack_sign'`) are enforced exactly; a signed slack does not make its row a hard equality or inequality. A hard-constraint mode (`C`x + `S`y = `b`_C imposed exactly) is not implemented. See [How CLSP Works](#how-clsp-works) for the mathematical details.

**Options:**

`'problem'` : *char*, default = `''`<br>
    Structural template for matrix construction: *"ap"* or *"tm"* (allocation/tabular matrix problem), *"cmls"* or *"rp"* (constrained-model least squares, requires both `C` and `M`), anything else (general problem with user-defined `C` and/or `M`). The type is recognized by a substring of the lower-cased string.

`'C'`, `'S'`, `'M'` : *numeric matrix* or `[]`<br>
    Blocks of the design matrix `A` = [`C` | `S`; `M` | `Q`]. For AP, `C` is constructed automatically and known values are specified in `M`; a supplied `C` with `m`·`p` columns is appended below the row and column sums. A scalar `C` or `M` is read as a 1 × 1 matrix.

`'b'` : *numeric vector*<br>
    Right-hand side, one entry per row of `A` (for AP: the row sums, the column sums, the rows of a supplied `C`, and the rows of `M`; the zeros of `zero_diagonal` are appended automatically). Required for a new specification; in a refit, a new `b` replaces the stored one.

`'m'`, `'p'` : *integer* or `[]`<br>
    Dimensions of X ∈ ℝ^{m×p}, relevant for AP. `x` is the row-major vectorization of X and is returned as an `m` × `p` matrix. In other problems, they only set the shape of `x`: `m`·`p` (or `m` or `p` alone, a divisor) must match the number of columns of `C` and `M`, and both must be positive whole numbers (else an `mclspl2:input` error).

`'i'`, `'j'` : *integer*, default = *1*<br>
    Grouping sizes for row and column sum constraints in AP (each row-sum row covers `i` consecutive rows of X, each column-sum row covers `j` consecutive columns; `m` and `p` must be divisible by `i` and `j`).

`'zero_diagonal'` : *logical*, default = `false`<br>
    If `true`, adds model rows x_kk = 0 for the diagonal of X in AP (least-squares rows, appended to `M` and `b`_M in this order; no row is merged or removed, so a known diagonal cell in `M` and its row x_kk = 0 are both fitted). For an exact zero, use `bounds` with lo = hi = 0 for these cells.

`'r'` : *integer*, default = *1*<br>
    Number of refinement iterations for the pseudoinverse-based estimator (≥ 1; used only if `M` rows are present). When `r` > 1, the slack block `Q` is set to diag(−sign(e_M)), where e_M = `b`_M − `M`x is the model-row residual, whose entries with |e_i| ≤ `tolerance`·max(‖`b`‖₂, ‖`M`x‖₂) are treated as exact zeros (see [Residual-Sign Refinement](#residual-sign-refinement-r--1)).

`'Z'` : *numeric matrix* or `[]`<br>
    A symmetric idempotent matrix (projector) defining the subspace for Bott–Duffin pseudoinversion, of size (n + s) × (n + s). If `[]`, the identity matrix is used (Moore–Penrose). With `bounds`, `slack_sign` or `scale`, `Z` must be diagonal (0/1).

`'rcond'` : *numeric*, *logical* or `[]`, default = `[]`<br>
    Relative cutoff on the singular values of `A`·`Z` that defines `A`_k, used in the first step, for w* and ρ, and in the constraint of the second step. `false` (the initial value, used when `[]`): sqrt(max(size(`A`))·eps); `true`: `tolerance`; a number: the given cutoff, finite and in [0, 1) (`NaN`, `Inf`, a negative value or a value ≥ 1, which would discard every singular value, raise an `mclspl2:input` error).

`'tolerance'` : *numeric* or `[]`, default = `[]` (sqrt(eps))<br>
    Convergence tolerance for the NRMSE change between refinement iterations. It also scales the rounding threshold for e_M, the bound and KKT tolerances of the bounded first step, and the bound tolerance of the second-step verification, tol_v = sqrt(`tolerance`)·s_u. It must be a finite positive number (else an `mclspl2:input` error).

`'iteration_limit'` : *integer* or `[]`, default = `[]` (*50*)<br>
    Limit of the refinement loop (`r` > 1), which stops as soon as the number of iterations exceeds `iteration_limit`; with `bounds` or `slack_sign`, also the maximum number of passes of the bounded first step (in each refinement iteration), after which the active set is continued (*'bvls fallback'*, as in Stata's `clspl2`). A positive whole number; very large values (e.g. 1e300) mean no practical limit.

`'final'` : *logical* or `[]`, default = `[]` (`true`)<br>
    If `true`, the convex program of the second step is solved (see [Step 2](#step-2-convex-correction)): `z` minimizes the L2 distance to `zhat0` subject to `A`_k`z` = w* and to `bounds` and `slack_sign`; a feasible anchor is returned without the Newton method; the solution is verified with tol_v. On failure, `z` = `zhat` is returned with a warning.

`'alpha'` : *numeric* or `[]`, default = `[]` (*1*)<br>
    The weight of the second step; mclspl2 solves Step 2 at α = 1 (Tikhonov regularization/Ridge, L2 norm) only, so `'alpha'` must be empty or 1 (else an `mclspl2:input` error). For the Lasso (α = 0) or the Elastic Net (0 < α < 1), use [mclsp](https://github.com/econcz/mclsp).

`'cond_tolerance'` : *numeric* or `[]`, default = `[]` (*1e-14*)<br>
    Singular-value cutoff for the custom condition number function.

`'bounds'` : `[]`, *[lo hi]* or *an n × 2 matrix*, default = `[]`<br>
    Bounds on the variables `x`, enforced in the first step by bounded-variable least squares on `A`_k (see [Bounds and Signed Slacks](#bounds-and-signed-slacks-bounded-variable-least-squares)) and imposed as constraints in the second step. One of: `[]` (no bounds); `[lo hi]` (the same bounds for all `x`); an n × 2 matrix with one row per variable (one pair per `x` variable, i.e. per column shared by `C` and `M`). ±`Inf` denotes an unbounded side, and `[-Inf Inf]` gives the same results as no bounds; lo ≤ hi is required and `NaN` is rejected. The bounds apply to x only (the slacks are restricted by `slack_sign`) and require a diagonal (0/1) `Z`. The coordinates excluded by `Z` (`Z`_jj = 0) are 0 in the first step, so their bounds must admit 0 (lo ≤ 0 ≤ hi), otherwise an `mclspl2:input` error is raised.

`'slack_sign'` : *logical* or `[]`, default = `[]` (`false`)<br>
    If `true`, the slack variables of the `S` block must be ≥ 0, i.e. S_ii = +1 encodes ≤ and S_ii = −1 encodes ≥ (enforced in the same way as `bounds`, requiring a diagonal (0/1) `Z`). The constraint rows remain least-squares rows, fitted exactly on their feasible side and in least squares on their infeasible side (see Example 3). The residual slacks (`Q`) are never constrained.

`'scale'` : *logical* or `[]`, default = `[]` (`false`)<br>
    If `true`, the columns of `A`·`Z` are equilibrated: both steps are solved for `A`·`Z`·D with D = diag(1/‖(`A`·`Z`)_j‖₂) (1 for zero columns) in the variables u = D⁻¹`z` (with the bounds divided accordingly), and `z` = D·u is returned. `rcond`, `rank` and `sv_discarded` then refer to the singular values of `A`·`Z`·D, and the minimum-norm selection (`zhat0`, Step 2 with α = 1) and the Step 2 norms are taken in u, i.e. in ‖D⁻¹`z`‖₂, so that the estimate of an underdetermined problem can differ from the unscaled one. Requires a diagonal (0/1) `Z`. The setting is stored and used by the diagnostic refits. See [Limitations](#limitations).

In `clspl2_solve`, an option that is not given keeps the stored setting, and without `'C'`, `'M'` and (`'m'`, `'p'`) the stored specification (`A_base`, i.e. `A` without `Q`) is reused, with a new `'b'` if given. The settings `final`, `rcond`, `tolerance`, `iteration_limit`, `Z`, `bounds`, `slack_sign` and `scale` and the fit specification (`problem`, `C`, `S`, `M`, `m`, `p`, `i`, `j`, `zero_diagonal`, stored in `spec`) are kept in the model and reused by the refits of `clspl2_corr` and `clspl2_ttest` with `'simulate'`.

**Errors and warnings:**<br>
An error with the identifier `mclspl2:input` is raised for malformed or inconsistent inputs (see [Errors](#errors-mclspl2input)), including complex or non-numeric data, malformed `'bounds'`, unknown options and flags that are not a single `true`/`false`. A warning with the identifier `mclspl2:warn` is issued if the bounded first step reaches `'iteration_limit'` passes (it is then continued) or does not converge (cycle or failed KKT verification; the last feasible estimate is kept), or if the second step falls back to `zhat`.

### The Model Struct

The model returned by `clspl2` is a struct; its fields have the names of the attributes of the pyclsp class:

| Field | Content |
|---|---|
| `A`, `A_base` | design matrix [`C` `S` 0; `M` 0 `Q`], where `Q` is empty (`r` = 1) or diag(−sign(e_M)) (`r` > 1), and the same matrix without `Q`, from which every refit starts |
| `spec` | inputs of the fit specification (a struct): `problem`, `C`, `S`, `M`, `m`, `p`, `i`, `j`, `zero_diagonal` |
| `C_idx`, `S_idx` | size [rows columns] of the `C` block, and the column range [first last] (1-based) of the `S` block in `A` (empty if last < first) |
| `b`, `Z` | right-hand side and projector |
| `rcond`, `tolerance`, `iteration_limit`, `final`, `alpha`, `bounds`, `slack_sign`, `scale` | settings of the fit (`bounds` as supplied) |
| `x_lb`, `x_ub` | normalized lower and upper bounds on `x` (−`Inf`/`Inf` if unbounded) |
| `zhat`, `zhat0` | first-step estimate and the unbounded first-step estimate `A`_k⁺`b` (for the final `Q` if `r` > 1), the anchor of the second step |
| `r`, `r_max` | number of refinement iterations performed and requested |
| `rank`, `sv_discarded` | effective rank of `A`·`Z` (of `A`·`Z`·D with `'scale', true`) and the singular values at or below the cutoff (empty if none) |
| `fixed`, `fixed_at` | logical vector over `z` of the components in the final working set of the first step (fixed at a bound; a free component can also end at a bound), and the first-step pass at which each was fixed (0 = free) |
| `z`, `x`, `y` | final solution (equal to `zhat` if the second step is disabled or falls back), its variable part (`m` × `p` matrix or column vector) and its slack part (the `S` slacks followed by the residual slacks of `Q`) |
| `rho` | smallest residual norm ‖`b` − w*‖₂ within the numerical range of `A` under the bounds (`NaN` if `'final', false`) |
| `residual` | ‖`b` − `A``z`‖₂ of the returned `z` with the original `A` |
| `status` | struct: `step1`, `rho`, `final`, `solver`, `polish`, `tol_v`, `kkt_error`, `scale`, `bound_error`, `eq_error` (see Example 10; `solver` and `polish` are empty and `tol_v` is `NaN` if the second step is skipped) |
| `kappaC`, `kappaB`, `kappaA` | spectral κ() of C_canon, of `A`·C_canon⁺ and of `A` |
| `nrmse`, `nrmse_partial`, `r2_partial` | NRMSE of the full system, NRMSE and R² of the `M` block (`NaN` without `M` rows) |
| `z_lower`, `z_upper`, `x_lower`, `x_upper`, `y_lower`, `y_upper` | heuristic condition-weighted sensitivity bands, `z` ∓ \|`z`\|·κ(`A`)·‖`b` − `A``z`‖₂ / ‖`b`‖₂; no statistical coverage is implied |
| `seed` | random seed of the Monte Carlo and bootstrap diagnostics (*123456789*), with which MATLAB's `rng` is seeded for every call |
| `rmsa`, `rmsa_i`, …, `rmsa_failures`, `nrmse_ttest`, `nrmse_ttest_failures` | results of the diagnostics, stored in the model returned by `clspl2_corr` and `clspl2_ttest` |

### Correlogram: `clspl2_corr`

```matlab
[res, model] = clspl2_corr(model, 'reset', false, 'threshold', 0)
```

Computes the structural correlogram of the CLSP constraint part: a row-deletion sensitivity analysis on the canonical constraint matrix [`C` | `S`], denoted as *C_canon*, which evaluates the marginal effect of each constraint row on numerical stability, angular alignment, and estimator sensitivity. For each row i of C_canon, it computes the Root Mean Square Alignment RMSA_i with all other rows, the changes in the condition numbers κ(`C`), κ(`B`) and κ(`A`) when row i is deleted, and the changes in `nrmse` and in the norms of `zhat`, `z` and `x`. Each deletion is followed by a refit with the fitted settings (`final`, `alpha`, `r`, `rcond`, `Z`, `tolerance`, `iteration_limit`, `bounds`, `slack_sign`, `scale`), i.e. k refits for k constraint rows. Warnings of the individual refits are silenced; the refits whose first step did not converge or whose second step fell back to `zhat` are counted and reported by one summary warning with their count and reasons.

The values are stored in the returned `model` and reused unless `'reset'` is `true` or the model was refitted; `'threshold'`, if positive, limits the output to constraints with RMSA_i >= `threshold`; it must be a finite number.

**Returns** a struct `res`: `constraint` (1-based indices), `rmsa_i`, `rmsa_dkappaC`, `rmsa_dkappaB`, `rmsa_dkappaA`, `rmsa_dnrmse`, `rmsa_dzhat`, `rmsa_dz`, `rmsa_dx` (per-row values), `rmsa` (total RMSA) and `failures` (number of failed refits), and the `model` with these values stored (MATLAB structs are values: keep the second output to keep them).

### t-Test: `clspl2_ttest`

```matlab
[res, model] = clspl2_ttest(model, 'sample_size', 50, 'seed', [], 'distribution', 'normal', ...
                          'partial', false, 'simulate', false)
```

Performs bootstrap or Monte Carlo t-tests on the NRMSE statistic: it either (a) resamples residuals via a nonparametric bootstrap to generate an empirical NRMSE sample, or (b) produces synthetic right-hand side vectors `b` from a given distribution and re-estimates the model with the fitted settings. It then runs a one-sample t-test of whether the mean of the resampled or simulated NRMSE values equals the observed NRMSE (see [Diagnostics](#diagnostics)).

`'sample_size'` is the size of the sample under H₀ (a whole number >= 2). `'seed'` overrides the stored seed (*123456789*); the generator is seeded with `rng(seed)` for every call and its previous state is restored afterwards. `'distribution'` is used only if `'simulate'` is `true`: one of *'normal'* (default), *'uniform'* (on [−1, 1]) and *'laplace'* (standard). With `'partial', true`, the test is run on the partial NRMSE: during simulation, the C-block entries are preserved and the M-block entries are simulated; the bootstrap resamples the model-row residual e_M = `b`_M − `M`x. Without `M` rows, a warning is issued and the full NRMSE is used. The sample is stored in `model.nrmse_ttest`.

**Returns** a struct `res`: `p_one_left` (P(nrmse ≤ null mean)), `p_one_right` (P(nrmse ≥ null mean)), `p_two_sided`, `nrmse` (observed value), `mean_null`, `std_null` and `failures` (number of failed refits, 0 for the bootstrap), and the `model` with the sample stored. The p-values are `NaN` (with one warning) if the observed NRMSE or the null sample is not finite (sd(`b`) = 0, or sd(`b`_M) = 0 for `'partial', true`; `mean_null` and `std_null` are then `NaN` for a non-finite null sample) or if the null sample has zero variance. An `mclspl2:input` error is raised for an invalid `'sample_size'` or `'distribution'`.

### Summary: `clspl2_summary`

```matlab
clspl2_summary(model)
s = clspl2_summary(model)
```

Without an output, `clspl2_summary` prints the tables of Examples 1 and 5 (*Estimator Configuration*, *Numerical Stability*, *Goodness of Fit*), including *Bounds (x)*, *Slack sign (S >= 0)*, *Column scaling*, *Fixed variables* and `rank`, and the RMSA block after `clspl2_corr`. With an output, it returns these values as a struct instead (`inverse` (*'Bott-Duffin'* or *'Moore-Penrose'*), `rcond`, `tolerance`, `iteration_limit`, `slack_sign`, `scale`, `r`, `r_max`, `rank`, `final`, `alpha`, `rho`, `residual`, `status`, `kappaC`, `kappaB`, `kappaA`, `r2_partial`, `nrmse`, `nrmse_partial`, the bands reduced to min, max, mean and sd, `seed`, `x_bounds` (*'none'*, *'[lo, hi]'* or the ranges of the lower and upper bounds) and `n_fixed` (number of components of z fixed at a bound in the first step)).

### Errors and Warnings: `mclspl2:input`, `mclspl2:warn`

Invalid inputs raise an error with the identifier `mclspl2:input` (the counterpart of pyclsp's *CLSPError* and rclsp's `clspError`), which can be caught selectively with `try … catch err, if ~strcmp(err.identifier, 'mclspl2:input'), rethrow(err); end, … end`. A numerical step that does not reach its target issues a warning with the identifier `mclspl2:warn` (see [Warnings and Troubleshooting](#warnings-and-troubleshooting)).

## Warnings and Troubleshooting

mclspl2 reports problems in two ways. Invalid inputs raise an error with the identifier `mclspl2:input`. A numerical step that does not reach its target issues a warning with the identifier `mclspl2:warn`, and the result is still returned: the fallback is recorded in `model.status` (see Example 10), which is the reliable way to check a fit programmatically. `warning('off', 'mclspl2:warn')` silences these warnings, and `warning('error', 'mclspl2:warn')` turns them into errors. `clspl2_corr` and `clspl2_ttest` with `'simulate'` silence the warnings of their individual refits and issue one summary warning instead.

### Warnings of `clspl2` and `clspl2_solve`

| Warning | Meaning | What to do |
|---|---|---|
| Bounded least-squares active set did not converge (iteration_limit); the active set was continued (*N* passes) | The active-set method of the bounded Step 1 reached `'iteration_limit'` passes; it was continued (as in Stata's `clspl2`, the counterpart of pyclsp's solver-based fallback), converged after *N* passes and passed the KKT verification; `status.step1` = *'bvls fallback'*. | Usually nothing: the result is a verified bounded least-squares solution. If it occurs often, check the scaling of the columns (`'scale', true`, see [Limitations](#limitations)) or, for *iteration_limit*, increase `'iteration_limit'`. |
| Bounded least-squares active set did not converge (*reason*); the last feasible estimate is kept | The active-set method cycled (*cycle*) or its solution failed the KKT verification (*KKT error … > tol_g = …*). zhat is the last feasible point of the active-set method: it satisfies the bounds but is not a verified minimizer; `status.step1` = *'not converged: \<reason\>'*, and `status.kkt_error` gives its KKT violation. Step 2 is still run, but its target w* is then not the bounded least-squares fit. | Do not use the estimate as a least-squares solution. Equilibrate the columns with `'scale', true` (or rescale the columns of `C`, `S` and `M` and the bounds yourself), or discard near-null directions with a larger `'rcond'` (Example 8). |
| Step 2 failed (*reason*); falling back to zhat | Step 2 was not accepted: the dual Newton method did not converge (*dual Newton did not converge (‖B·u − c‖₂ = …)*), or its solution failed the verification (*verification failed: …*, *objective … exceeds that of zhat, …*). z = zhat, `status.final` = *'fallback: \<reason\>'*, and `residual` is that of zhat. | The Step 1 estimate remains a (bounded) least-squares solution; only the selection by α is lost. Try `'scale', true`, or a larger `'rcond'` for a nearly rank-deficient system. Without active bounds or signed slacks and with a diagonal `Z`, Step 2 does not change zhat, and `'final', false` skips it. |

With sd(`b`) = 0, `clspl2` issues no warning: NRMSE is `Inf`, R² is `NaN`, and for `'r'` > 1 the iteration stops after the second iteration.

### Warnings of the Diagnostics

| Warning | Meaning | What to do |
|---|---|---|
| corr(): *N* of *k* refits failed (*reasons*) | *N* of the *k* row-deletion refits had a Step 1 that did not converge (*step1: …*) or a Step 2 fallback (*final: …*); counted in `model.rmsa_failures`. Their values are still included in the correlogram. | Interpret the affected rows with care; the causes are those of the `clspl2` warnings above. |
| ttest(): *N* of *S* refits failed (*reasons*) | The same for the refits of `clspl2_ttest(model, 'simulate', true)`; counted in `failures` of the result. Their NRMSE values are still included in the null sample. | As above. |
| No M-block present in A; falling back to full NRMSE t-test. | `'partial', true` for a model without model rows. | Use `'partial', false`. |
| The NRMSE is not finite (sd(b) = 0); p-values are undefined (nan). | The observed NRMSE or a value of the null sample is `Inf`, i.e. sd(`b`) = 0 (sd(`b`_M) = 0 for `'partial', true`); the p-values are `NaN`, and so are `mean_null` and `std_null` if the null sample is not finite. | Expected for a constant right-hand side; use `residual` instead of the normalized statistics. |
| The null NRMSE sample has zero variance; p-values are undefined (nan). | All values of the (finite) null sample are equal, e.g. for an exact fit, so no t-statistic exists. | Check the model; no test is possible. |

### Errors (`mclspl2:input`)

| Message | Cause and remedy |
|---|---|
| Right-hand side vector b must be provided. | `'b'` is missing in a fit with new `'C'`, `'M'` or (`'m'`, `'p'`). |
| At least one of C, M, m, or p must be provided. / At least one of C or M must be provided. | No specification is given and none is stored (a first fit needs `'C'` and/or `'M'`, or `'m'` and `'p'` for AP (TM)). |
| Both m and p must be specified. | An AP (TM) problem without `'m'` or `'p'`; note that any `'problem'` string containing *'ap'* or *'tm'* selects AP (TM). |
| m = … must be divisible by i = …. / p = … must be divisible by j = …. | Group sizes that do not divide the dimensions of X. |
| m must be a positive whole number. (likewise `p`, `i`, `j`) | A dimension or group size that is not a real, finite, positive whole number (e.g. 2.9, 0, `NaN`, `true`). |
| C must have … columns. | A `'C'` supplied to an AP (TM) problem must have `m`·`p` columns. |
| Both C and M must be provided. | A CMLS (RP) problem requires both blocks. |
| C and S must have the same number of rows: …. / C and M must have the same number of columns: …. | Non-conformable blocks. |
| m = … and p = … do not match the … columns of C and M (x is m x p). | In a general problem, `m`·`p` (or `m` or `p` alone, a divisor) must equal the number of columns. |
| The matrix A and vector b must have the same number of rows: …. | `'b'` must have one entry per row of `A`: the constraint rows (for AP (TM), the totals and then the rows of a supplied `'C'`), then the model rows (the zeros of `'zero_diagonal'` are appended automatically). |
| b must have … rows (C and M; the … zero-diagonal rows are appended), got …. | With `zero_diagonal`, `b` holds the rows of `C` and `M` only, and the zeros are appended; a surplus entry was dropped without notice. |
| C, S, M, Q and b must be finite (no NaN or inf). / C, S, M, b and Z must be finite (no NaN or inf). | Non-finite entries in the blocks, in `'b'` or in `'Z'`; they are rejected before the SVD. |
| C must be a real numeric matrix. / C must have at most 2 dimensions. (likewise `S`, `M`, `Z`) / b must be a real numeric vector. / b must have at most 1 dimension, got 2. | Inputs must be real numeric arrays (logical arrays are read as 0/1, sparse ones as dense); a scalar `'C'` or `'M'` is a 1 × 1 matrix and a scalar `'b'` a vector of length 1. Complex, non-numeric (e.g. `char`, `cell`, `struct`) or higher-dimensional inputs and a matrix as `'b'` are rejected. |
| problem must be a string. | A `'problem'` that is not a character vector or string. |
| Number of refinement iterations r must be >= 1. | Invalid `'r'`. |
| iteration_limit must be a positive whole number. | An `'iteration_limit'` that is not a finite whole number >= 1. |
| corr() requires a fitted model. / ttest() requires a fitted model. / clspl2_solve() requires a CLSP model. | A diagnostic or a refit called with a struct that is not a fitted model of `clspl2`. |
| Matrix Z must be symmetric, idempotent and match the number of columns in A: …. | `'Z'` acts on all columns of `A` (x and the slacks of `S`), so it is (n + s) × (n + s). The message gives the expected and the actual shape, or says that a `Z` of the right shape is not symmetric and idempotent (within `tolerance`). |
| bounds must be empty, a [lo hi] pair, or an … x 2 (or 1 x 2) matrix of [lo hi] pairs with lo <= hi. | Malformed `'bounds'`, `NaN`, or lo > hi. |
| bounds require a diagonal (0/1) Z. / scale requires a diagonal (0/1) Z. | `'bounds'`, `'slack_sign'` or `'scale'` combined with a non-diagonal `'Z'`. |
| bounds conflict with Z: a coordinate excluded by Z (Z_jj = 0) is 0, but its bounds exclude 0. | A coordinate excluded by `'Z'` must admit 0. |
| rcond must be empty, true, false or a finite number in [0, 1). / tolerance must be a finite positive number. / cond_tolerance must be empty or a finite number in [0, 1). | An invalid cutoff (e.g. `NaN`, which would discard every singular value) or tolerance. |
| … must be empty, true or false. / … must be true or false, got …. | A flag (`'final'`, `'slack_sign'`, `'scale'`, `'zero_diagonal'`, `'partial'`, `'simulate'`, `'reset'`) that is not a single logical or 0/1. |
| clsp: options must be name-value pairs. / clsp: unknown option '…'. / clsp: option names must be strings. | Malformed name-value arguments (the prefix names the function). |
| seed must be empty or an integer in [0, 2^32 - 1], got …. | A `'seed'` of the diagnostics outside the range of MATLAB's `rng`. |
| mclspl2 solves Step 2 at alpha = 1 (Ridge); alpha must be empty or 1. | An `'alpha'` other than 1; use mclsp for other values. |
| Pseudoinverse estimate zhat failed. | The Step 1 estimate is not finite (e.g. by overflow for extremely large entries). |
| sample_size must be an integer >= 2, got …. / Unsupported distribution: …. | Invalid arguments of `clspl2_ttest`. |
| threshold must be a finite number. | A `'threshold'` of `clspl2_corr` that is not a finite real number. |

## Limitations

- **Soft constraint rows.** The rows of `C` are least-squares rows like those of `M`: in an inconsistent system, they are traded off against the model rows and are not met exactly (Examples 1, 5 and 9). A hard-constraint mode is not implemented. Exact restrictions are available only as `bounds` on x (box and sign restrictions, lo = hi to fix a value, Examples 2 and 9). A large row weight approximates a linear restriction at the cost of a larger κ(`A`) (Example 3), and `r` > 1 meets the constraint rows exactly only under the conditions stated in [Residual-Sign Refinement](#residual-sign-refinement-r--1), by changing the estimator (Example 7).
- **Signed slacks are not hard inequalities.** `'slack_sign', true` restricts the sign of the slacks of `S`, so that an inequality row is free on its feasible side; on its infeasible side, it remains a least-squares row (Example 3).
- **Step 2 needs active bounds.** Without active `bounds` or `slack_sign` and with a diagonal `Z` (in particular `Z` = I), Step 2 returns zhat (the feasible anchor, without the Newton method), for consistent and inconsistent systems alike.
- **Numerical range.** All steps use `A`_k, so ρ, `rank` and the estimate depend on the cutoff `rcond`: a discarded singular value is treated as exactly zero, even if the full system has an exact solution, and ρ is the smallest residual only within the numerical range of `A` (Example 8). `kappaA` and the sensitivity bands are computed from `A` itself. The default cutoff sqrt(max(size(`A`))·eps) grows with the number of rows, so duplicating rows can discard a direction near the cutoff: `C` = diag(1, 2.5·10⁻⁸) with `b` = (1, 1) gives x = (1, 4·10⁷), but the same rows stacked twice give (1, 0). Pass a numeric `rcond` to compare fits of different sizes on the same numerical range.
- **Ill-conditioning is reported, not removed.** A singular value above the cutoff is kept, and the estimate inherits its sensitivity: for `M` = diag(1, 10⁻⁶), changing b₂ from 10⁻⁶ to 2·10⁻⁶ changes x₂ from 1 to 2. `'rcond', 1e-5` discards that direction (x₂ = 0 in both cases) at the cost of a larger residual. Step 2 selects among solutions with the same fit and does not regularize this sensitivity away; `kappaA` and the sensitivity bands show it.
- **Which minimizer.** With bounds, Step 1 returns a bounded least-squares minimizer on `A`_k: its fitted vector is unique, but zhat itself is unique only if the free columns have full column rank. The minimum-norm (bounded) least-squares solution is obtained only by Step 2 with α = 1 and `Z` = I (exact up to rounding, since the dual Newton method solves the Step 2 program exactly).
- **Units and `r` > 1.** Multiplying `C`, `S`, `M` and `b` by a common factor leaves the estimate unchanged for `r` = 1 without `scale`, and with `'scale', true` (tested for factors from 10⁻¹² to 10⁴, and without `scale` up to 10⁹; before the bound tolerance of Step 1 and the rows of Step 2 followed the scale of `A`, a factor of 10⁹ changed the Step 1 estimate and one of 10⁶ the Step 2 estimate), since the tolerances follow the scale of the problem. For `r` > 1 and `'scale', false`, it does not: the refinement block `Q` = diag(−sign(e_M)) has entries ±1 in any units, so the minimum-norm trade-off between x and the `Q` slacks depends on the units of `M` and `b` (for `C`, `M`, `b` multiplied by 10⁻⁹, x can change by the order of x itself). With `'scale', true`, the columns of `Q` are equilibrated like the others, and the estimate does not depend on a common factor.
- **Scaling.** The tolerances are relative (to max|`b`| / max|`A`·`Z`|, ‖`A`_kᵀ`b`‖_∞, ‖`b`‖₂, the scale s_u of the unknowns and σ_max), but by default the columns are not scaled, and columns of very different magnitude are hard for both steps: the bounded Step 1 may then fall back or not converge, and Step 2 may fall back to zhat. With `'scale', true` (or with columns rescaled to unit norm before the fit), such failures are rare. The fallbacks keep a feasible Step 1 estimate and are reported (see [Warnings and Troubleshooting](#warnings-and-troubleshooting)). If no singular values are discarded, scaling does not change the (bounded) least-squares fit, but it changes the minimum-norm selection of underdetermined problems, which is then made in the scaled variables (see `scale` in [`clspl2`](#estimator-clspl2-and-clspl2_solve)).
- **Heuristic diagnostics.** The t-tests compare the observed NRMSE with the mean of a resampled or simulated null sample (for the bootstrap, close to the observed value by construction); the sensitivity bands are condition-weighted heuristics without statistical coverage; the RMSA and the correlogram describe the geometry of the constraint rows and the effect of deleting them, not statistical significance. The diagnostic refits that failed are counted but still included (see [Diagnostics](#diagnostics)).
- **Dense linear algebra and problem size.** All matrices are dense MATLAB matrices (sparse inputs are converted), including the projector `Z` of size (n + s) × (n + s), which is stored also when it is the identity. Every fit computes an SVD of `A`·`Z` (in every refinement iteration), checks the idempotency of `Z` by the dense product `Z`·`Z`, and solves the dual of Step 2 by Newton steps with dense linear algebra, so time and memory grow quickly with the number of unknowns; `clspl2_corr` (k refits) and `clspl2_ttest(model, 'simulate', true)` (`sample_size` refits) multiply the cost.

## MATLAB-Specific Differences

mclspl2 1.0.0 follows pyclsp 5.0.0 at α = 1 in its algorithm, defaults, statuses, warnings and errors. The differences are:

- **α = 1 only.** Step 2 is the minimum-norm (Ridge) correction, solved exactly by a dual semismooth Newton method (`status.solver` = `'dual Newton (MATLAB)'`, `status.polish` = `'n/a'`); there is no Lasso or Elastic Net and no `cv_alpha` (they need a convex solver; see mclsp, CLSP.jl, pyclsp or rclsp). As in Stata's `clspl2`, a BVLS that does not converge within `iteration_limit` is continued (`'bvls fallback'`) instead of solved by a solver.
- **Value semantics.** MATLAB structs are values: `clspl2_corr` and `clspl2_ttest` return the updated model as a second output.
- **Random numbers.** `clspl2_ttest` seeds the generator with `rng(seed)` (the stored seed, 123456789, or the given one) for every call and restores its state afterwards, also after an error; the samples differ from those of pyclsp and rclsp. The sample is recomputed on every call (pyclsp and rclsp cache it by settings): with the same seed, a repeated call gives the same sample, and `'reset'` is accepted for API parity only.
- **Indexing and types.** Indices are 1-based (`C_idx`, `S_idx`, `constraint`); `[]` replaces *None*; `bounds` use `-Inf`/`Inf` for an unbounded side (NaN is an error). Text, complex and other non-numeric inputs are errors (`mclspl2:input`), also in refits and in the diagnostics; sparse matrices are used as dense ones.
- **GNU Octave.** Tested with GNU Octave 11.3 (also with the optim package). GNU Octave 7.3 is not supported: with its LAPACK rounding, the active set of Step 1 (that of pyclsp) does not converge on a rank-deficient table with equal bounds (a warning and `'not converged: <reason>'`), which MATLAB, Octave 11.3 and pyclsp solve exactly.

`tests/test_mclspl2.m` (52 tests, MATLAB and GNU Octave) checks the estimator against reference fits and a correlogram of pyclsp 5.0.0, and the regressions of the release check:

On 103 random problems at α = 1 (general, AP and CMLS problems with bounds, signed slacks, scaling, refinement, grouped totals, a zero diagonal and a Z mask), mclspl2 (MATLAB R2026b, GNU Octave 11.3) and pyclsp 5.0.0 gave the same statuses, z within 4.1·10⁻¹³ and the same residual; the correlogram agreed to all 15 printed digits.

```matlab
addpath('path/to/mclspl2/tests'); test_mclspl2
```

## What's New in 1.0.1

Version 1.0.1 fixes the defects found in an external review (as pyclsp and pytmpinv 5.0.1); the full list of changes is in [CHANGELOG.md](CHANGELOG.md).

- The bound tolerance of the bounded first step no longer has a floor of 1: it is `tolerance`·max|`b`| / max|`A`·`Z`| in the units of z (`tolerance` if `b` = 0) instead of `tolerance`·max(1, max|`b`| / max|`A`·`Z`|), which was absolute for data in small units (e.g. a table in units of 10⁻⁹), so that the bounded fit (at α = 1) no longer depends on the units of the data. Found in an external review.
- With `'zero_diagonal', true`, a `b` with more entries than the rows of `C` and `M` raises an error ("b must have … rows (C and M; the … zero-diagonal rows are appended), got ….") instead of dropping the surplus entries without notice. Found in an external review.
- `clspl2_corr` refits with the `cond_tolerance` of the fit (new attribute `cond_tolerance`) instead of the default, so that the condition numbers of the deletion fits use the cutoff of the baseline. Found in an external review.
- The error for an invalid `Z` says whether its shape is wrong or a `Z` of the right shape is not symmetric and idempotent (within `tolerance`).
- The check that `Z` is symmetric and idempotent is absolute, within `tolerance` (the entries of a projector are at most 1 in absolute value): a relative term of 10⁻⁵ (as in numpy's `allclose`) accepted e.g. `Z` = 0.999995 with `tolerance` = 10⁻¹², whose fit was *'optimal'* with ρ = 0 and a residual of 5·10⁻⁶. Found in an external review.
- Documentation: the cutoff of the Gram-matrix route is squared on the eigenvalues; `fixed` is the final working set of the first step (a free variable can also end at a bound); the t-test p-values are descriptive (the denominator is the Monte Carlo standard error).

## What's New in 1.0.0

Version 1.0.0 is the first release: the MATLAB implementation of the methodology of pyclsp 5.0.0 and rclsp 3.0.0 at α = 1, without toolboxes, after Stata's clspl2 2.0.0; the full list is in [CHANGELOG.md](CHANGELOG.md).

- `clspl2` and `clspl2_solve`: the two-step CLSP estimator with the canonical form `A` = [`C` | `S`; `M` | `Q`] (AP (TM), CMLS (RP) and general problems), the iterated (`'r'` > 1), bounded (`'bounds'`, `'slack_sign'`) and scaled (`'scale'`) first step on `A`_k (bounded-variable least squares verified by the KKT conditions, continued after `'iteration_limit'` passes as in Stata's clspl2) and the verified second step at α = 1.
- The exact dual semismooth Newton method of Step 2: a regularized Newton direction, the exact maximizer of the dual along it, and a solve on the identified face if the multipliers stall in floating point, so that it converges also when the solution lies on the bounds.
- `clspl2_corr`, `clspl2_ttest` and `clspl2_summary`, the diagnostics of pyclsp.
- Input validation with `mclspl2:input`: real numeric `C`, `S`, `M`, `b` and `Z` (also in refits; sparse ones as dense), real scalar options and flags, seeds in [0, 2^32 − 1], and a fitted model for the diagnostics.
- Test suite `tests/test_mclspl2.m` (52 tests, MATLAB and GNU Octave).

## Citing

If you use CLSP in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

mclspl2, version 1.0.1: A Modular Two-Step Convex Optimization Estimator for Ill-Posed Problems [MATLAB package]. [https://github.com/econcz/mclspl2](https://github.com/econcz/mclspl2)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{mclspl2,
  title   = {mclspl2: A Modular Two-Step Convex Optimization Estimator for
             Ill-Posed Problems},
  note    = {MATLAB package version 1.0.1},
  url     = {https://github.com/econcz/mclspl2}
}
```

## Acknowledgements

The preparation of versions 1.0.0 and 1.0.1 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
