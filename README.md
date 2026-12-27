# mclspl2 — Convex Least Squares Programming for MATLAB (α = 1)

[![View mclspl2 on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185404-mclspl2)

![mclspl2: the solution nearest to the first estimate](resources/mclspl2.png)

**Convex Least Squares Programming (CLSP)** is a two-step estimator for underdetermined, ill-posed or structurally constrained least-squares problems. It combines a pseudoinverse-based estimate with a convex-programming correction. mclspl2 implements the Ridge correction (α = 1) and solves it without toolboxes.

All rows of the system, the constraint rows included, are fitted in least squares. Only bounds on the unknowns and the signs of the slack variables are enforced exactly (see [How CLSP Works](#how-clsp-works) and [Limitations](#limitations)).

The cutoff on small singular values (`'rcond'`), the condition-number diagnostics and the verification of the correction make ill-conditioning visible and controllable. They do not remove the sensitivity of an ill-conditioned problem itself (see [Limitations](#limitations)).

The package also provides numerical stability analysis and CLSP-specific diagnostics: partial R², normalized RMSE (NRMSE), Monte Carlo t-tests for the mean NRMSE and heuristic sensitivity bands based on condition numbers. All calculations use double precision.

The method is described in Bolotov (2025), see [Bibliography](#bibliography). Version 1.1.4 of mclspl2 implements the methodology of version 5.1.0 of the Python package [pyclsp](https://github.com/econcz/pyclsp) and version 3.1.0 of the R package [rclsp](https://cran.r-project.org/package=rclsp) with Step 2 at α = 1 (Ridge), like Stata's `clspl2` 2.1.0. Every tolerance of a row or a variable is componentwise, in its own terms, so that small values next to large ones are estimated and checked in their own scale.

mclspl2 requires no toolboxes, and it also runs in GNU Octave (tested with 11.3; Octave 7 is not supported, see [MATLAB-Specific Differences](#matlab-specific-differences)). The full version (every α, Optimization Toolbox) is [mclsp](https://github.com/econcz/mclsp), like Stata's `clsp`. The [MATLAB-specific differences](#matlab-specific-differences) are listed below. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

## Contents

- [Installation](#installation)
- [How CLSP Works](#how-clsp-works): [Problem Types](#problem-types), [The Canonical Form](#the-canonical-form), [Notation](#notation), [Step 1](#step-1-pseudoinverse-estimate), [Step 2](#step-2-convex-correction), [Connected Blocks and Row Scales](#connected-blocks-and-row-scales), [Diagnostics](#diagnostics)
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
- [What's New in 1.1.4](#whats-new-in-114)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

In MATLAB, install mclspl2 from [File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/185404-mclspl2) (Add-Ons › Get Add-Ons) or by opening `mclspl2.mltbx` from the [latest release](https://github.com/econcz/mclspl2/releases/latest). The conda channel ilyabolotov has the package `matlab-mclspl2` (`conda install -c ilyabolotov matlab-mclspl2`). In GNU Octave, run `pkg install https://github.com/econcz/mclspl2/releases/download/v1.1.4/mclspl2-1.1.4.tar.gz` and `pkg load mclspl2`.

To use a copy of the source instead, add the folder to the path:

```matlab
addpath('path/to/mclspl2')
```

mclspl2 is written for MATLAB R2016b or later (no toolboxes) and GNU Octave 11; it was tested on MATLAB R2026b and R2025b and on GNU Octave 11.3, not on R2016b itself.

## How CLSP Works

### In Plain Terms

CLSP writes an estimation problem as one linear system `A`z = `b` and solves it in two steps. The rows of `A` are of two kinds:

- *constraint rows* (`C`), e.g. known totals or linear restrictions on the unknowns x;
- *model rows* (`M`), e.g. the observations of a regression or the known cells of a table.

An inequality is written as an equality with a slack variable (`S`). The system is usually underdetermined (more unknowns than independent equations), inconsistent (no exact solution) or both.

1. **Step 1** finds the best least-squares fit: the minimum-norm pseudoinverse solution, or, with `'bounds'` on x, a bounded least-squares solution (bounded-variable least squares, BVLS).
2. **Step 2** (optional) keeps this fit and selects, among all solutions that attain it, the one closest to the unbounded pseudoinverse estimate `zhat0` in the Ridge (L2) sense, subject to the bounds. `zhat0` is the Step 1 solution before bounds and slack signs are enforced; without them, the two coincide.

mclspl2 solves Step 2 at α = 1 only, exactly by a dual semismooth Newton method without toolboxes; pyclsp, rclsp and mclsp also offer the Lasso (L1) and the Elastic Net. The package then reports condition numbers, goodness-of-fit statistics, a row-deletion correlogram of the constraint rows, t-tests on the NRMSE and heuristic sensitivity bands.

Three properties matter most in practice:

- **All rows are least-squares rows**, the constraint rows `C` included. In an inconsistent system, the fit of the `C` rows is traded off against the fit of the `M` rows, although an individual row can still be met exactly. Only `'bounds'` on x and the sign of the `S` slacks (`'slack_sign'`) are enforced exactly; a signed slack does not make its row a hard equality or inequality ([Example 3](#3-inequality-constraints-via-s-and-slack_sign)). A hard-constraint mode (`C`x + `S`y = `b`_C imposed exactly) is not implemented.
- **Both steps work with the numerical range of `A`**: singular values below a relative cutoff (`'rcond'`) are treated as zero. ρ measures the fit of this *retained* system; `residual` measures the fit of the returned estimate on the *original* `A` ([Step 2](#step-2-convex-correction)).
- **Ill-conditioning is made visible, not removed.** The cutoff `'rcond'`, the condition numbers and the verification of Step 2 make it visible and controllable; the sensitivity of an ill-conditioned problem itself remains ([Limitations](#limitations)).

### Problem Types

The argument `'problem'` of `clspl2` selects how `A` is built. It is matched by a substring of the lower-cased string (*'ap'*, *'tm'*, *'cmls'* or *'rp'* anywhere in it, so that e.g. *'tmp'* also selects AP).

| `'problem'` | How `A` and `b` are built | Examples |
|---|---|---|
| `''` (default): general problem | `A` = [`C` `S` 0; `M` 0 `Q`] from the supplied blocks, at least one of `C` and `M`; a missing block is a zero block of conformable size (no `S`: no slack columns; no `C`: no constraint rows). `b` is `b`_C followed by `b`_M. | 6–8, 11 |
| `'ap'` or `'tm'`: allocation and tabular-matrix problems, AP (TM) | The unknowns are the cells of X ∈ ℝ^{m×p}, stored row by row in x and returned as an `m` × `p` matrix. The constraint rows are built from `m`, `p`, `i` and `j`: `m`/`i` row-sum rows (each covering `i` consecutive rows of X) and `p`/`j` column-sum rows (each covering `j` consecutive columns), and `b` starts with these totals. A supplied `C` (with `m`·`p` columns) is appended below them; `M` holds the model rows, e.g. the selection of known cells. | 2, 4, 9 |
| `'cmls'` or `'rp'`: regression-type problems, CMLS (RP) | As for a general problem, but both `C` and `M` are required, e.g. `M` = a regression design matrix with `b`_M = y and `C` = linear restrictions on the coefficients. | 1, 3, 5, 10 |

`'zero_diagonal', true` (AP (TM) only) adds the min(`m`, `p`) model rows x_kk = 0 and appends the zeros to `b`. These rows are least-squares rows like all others; an exact zero requires `bounds` with lo = hi = 0 ([Example 9](#9-ap-tm-with-grouped-totals-and-a-zero-diagonal)).

The companion packages [mtmpinvl2](https://github.com/econcz/mtmpinvl2) (tabular matrix problems) and [mlppinvl2](https://github.com/econcz/mlppinvl2) (linear programming via regularized least squares) are built on mclspl2 and documented separately; [mtmpinv](https://github.com/econcz/mtmpinv) and [mlppinv](https://github.com/econcz/mlppinv) are their versions for every α.

### The Canonical Form

```text
A z = b,      A = [ C  S  0 ]      z = [ x     ]      b = [ b_C ]
                  [ M  0  Q ]          [ y     ]          [ b_M ]
                                       [ y_res ]
```

- x ∈ ℝⁿ are the unknowns of interest, returned as `model.x` (for AP (TM), the m × p matrix X stored row by row, n = m·p).
- `C` (k × n) are the constraint rows with right-hand side `b`_C. For AP (TM), the row- and column-sum rows are built from `m`, `p`, `i` and `j`, and a supplied `C` is appended below them.
- `S` (k × s) holds the coefficients of the slacks y of the constraint rows, e.g. S_ii = +1 for a "≤" row and S_ii = −1 for a "≥" row. It restricts the fit only if the slacks are signed (`'slack_sign', true`).
- `M` (l × n) are the model rows with right-hand side `b`_M, e.g. a regression design matrix or the selection of known cells.
- `Q` (l × l) holds the coefficients of the residual slacks y_res. It is empty unless `r` > 1 and is rebuilt by every fit ([Residual-Sign Refinement](#residual-sign-refinement-r--1)).
- `Z` is a symmetric idempotent matrix (a projector) on the space of z. With `Z` = I (the default), Step 1 uses the Moore–Penrose inverse; otherwise, the Bott–Duffin inverse restricts the estimate to the range of `Z`.

The slacks (y, y_res) are returned together as `model.y`; `model.S_idx` gives the column range of y in `A`.

### Notation

| Symbol | Meaning | In the package (`model = clspl2(...)`) |
|---|---|---|
| `A` | canonical design matrix [`C` `S` 0; `M` 0 `Q`] | `model.A`; `model.A_base` without `Q` |
| `b` = (`b`_C, `b`_M) | right-hand side: constraint rows, then model rows | `model.b` |
| `C` | constraint rows, k × n | `model.A(1:k, 1:n)`, `model.C_idx` = [k n] |
| `S` | coefficients of the slacks y of the constraint rows, k × s | columns `model.S_idx(1):model.S_idx(2)` of `A` (none if the second index is smaller) |
| `M` | model rows, l × n | `model.A((k + 1):(k + l), 1:n)` |
| `Q` | coefficients of the residual slacks y_res, l × l (only for `r` > 1) | last l columns of `model.A` |
| `Z` | projector on the space of z (`Z` = I: Moore–Penrose; otherwise Bott–Duffin) | `model.Z` |
| z = (x, y, y_res) | all unknowns: x (n), the slacks y (s) and the residual slacks y_res | `model.z`; `model.x`; `model.y` = (y, y_res) |
| `A`_k | `A`·`Z` with the singular values σ ≤ `rcond`·σ_max set to zero (SVD `A`·`Z` = UΣVᵀ; U_k, Σ_k, V_k are the retained parts); `A`·`Z`·D with `'scale', true` | `model.rank`, `model.sv_discarded` |
| zhat0 | unbounded Step 1 estimate `A`_k⁺`b` (D·`A`_k⁺`b` with `'scale', true`), the anchor of Step 2 | `model.zhat0` |
| zhat | Step 1 estimate: zhat0 without bounds, otherwise the BVLS solution on `A`_k | `model.zhat` |
| w* | fitted vector `A`_k·zhat, the target of Step 2 (`A`_k z = w*) | not stored; see `model.rho` and `model.status.eq_error` |
| ρ | ‖`b` − w*‖₂, the smallest residual norm of the retained system `A`_k under the bounds | `model.rho` |
| α | weight of the Step 2 objective (0: Lasso, 1: Ridge, in between: Elastic Net); always 1 in mclspl2 | `model.alpha` |
| m, p | dimensions of X in AP (TM) problems (n = m·p) | `model.x` is `m` × `p` |
| k | number of constraint rows (for AP (TM), the built totals plus the rows of a supplied `C`); the subscript k of `A`_k, U_k, Σ_k, V_k refers to the retained singular values, not to this number | `model.C_idx(1)` |
| n, s, l | numbers of unknowns x, of slacks y and of model rows | `model.C_idx(2)`, `model.S_idx`, `size(model.A, 1)` − k |

### Step 1: Pseudoinverse Estimate

```text
A_k   = U_k Σ_k V_kᵀ    (SVD of A·Z, singular values σ ≤ rcond·σ_max set to zero)
zhat0 = A_k⁺ b
```

For `Z` = I, zhat0 is the minimum-norm least-squares solution of `A`_k z = `b`, which is that of `A`z = `b` when no singular value is discarded. One numerical-rank policy holds throughout: `A`_k, computed from one SVD, replaces `A`·`Z` in the Step 1 estimate, in the bounded least-squares problem (including its reduced free-column problems) and its KKT check, in the target w* and ρ and in the Step 2 constraint. No second `rcond`-type cutoff is applied: a direction kept in `A`_k is kept in every reduced problem, which uses only a machine-precision cutoff, and the condition numbers use `cond_tolerance` ([Diagnostics](#diagnostics)).

**Exact zero rows.** A row of `A`·`Z` whose coefficients are all exactly 0 is left out of `A`_k: with b_i = 0 it changes nothing, and with b_i ≠ 0 (an inconsistent zero row) it only adds b_i² to ρ² and to `residual`² (its w*_i is 0). It does not count in the default cutoff (with it, a zero row appended to diag(1, 2.3·10⁻⁸) discarded 2.3·10⁻⁸, and x₂ = 4.3·10⁷ became 0), and `sv_discarded`, which holds min(m, n) − `rank` values (m × n the size of `A`·`Z`), shows a zero for it only while the rows kept are fewer than the columns. Kept in, a zero row made the rows of `A`_k dependent, which switched on tolerances in the scale of the largest rows (in pyclsp 5.0.1, a zero row appended to the seven-unknown model at 8.2·10¹⁵ of *Feasible anchor* in [Solver and Verification](#solver-and-verification) returned its rows of 23 as (4.6, 0, 0, 0)).

**Iterative refinement.** zhat0 = V_kΣ_k⁻¹U_kᵀ`b` and the least-squares solutions of Step 1 on the free columns (see below) are refined once: the residual of every row of `A`_k is solved again with the same pseudoinverse, and the correction is kept if no row's residual grows by more than its rounding, 10·eps·(n_i + 1)·(|`A`_k|·|z| + |`b`|)_i (n_i: the nonzero coefficients of row i). The SVD and the basis U_k mix the rows at the rounding level of the largest ones, so that the accuracy of a small row next to large ones depended on the BLAS (with OpenBLAS, pyclsp 5.0.1 met the rows x₁ + 2x₂ + x₃ + x₄ = 23 and 2(x₂ + x₃ + x₄) = 23 next to a row of 8.2·10¹⁴ only to x₁ = 7.44 instead of 7.5). The correction solves the residual of each row in its own scale; it lies in the range of the pseudoinverse, so that zhat0 stays the minimum-norm solution.

- **Cutoff.** The default (`'rcond', false`) is sqrt(max(m, n)·eps), with m the rows of `A` that are not exactly zero (see *Exact zero rows*) and n its columns. It reproduces the effective cutoff of the normal-equations form, is robust to the structural rank deficiency of AP (TM) problems and grows with the number of rows ([Limitations](#limitations)). `'rcond', true` uses `tolerance`; a number is used as given. The effective rank is reported in `model.rank` and the discarded singular values in `model.sv_discarded` (empty if none).
- **A discarded singular value is an exact zero.** With `A` = diag(1, 10⁻⁹) and `b` = (1, 2), the default cutoff gives x = (1, 0) and ρ = 2, although (1, 2·10⁹) fits `b` exactly ([Example 8](#8-truncation-of-small-singular-values-rcond)).
- **Bounds.** If `'bounds'` with a finite side are set, or `'slack_sign', true` with an `S` block that has columns, Step 1 solves the bounded problem below. Unbounded variables (`'bounds', [-Inf Inf]`) are the same problem as no bounds and give identical results.

#### Bounds and Signed Slacks (Bounded-Variable Least Squares)

```text
min ‖b − A_k z‖₂   subject to   lb ≤ z ≤ ub   (z restricted to the coordinates admitted by Z)
```

The problem is solved by bounded-variable least squares, the Lawson–Hanson active-set method in the bounded form of Stark and Parker. Its iterates are always feasible, and a bound-violating estimate is never returned.

- **Outcome.** `model.status.step1` is *'converged'*, *'bvls fallback'* (the active set was continued with Bland's rule after a failure, converged and passed the verification; with a warning) or *'not converged: \<reason\>'* (the last feasible point is kept, with a warning). On convergence (*'converged'* or *'bvls fallback'*), zhat satisfies the KKT conditions of the bounded problem on `A`_k for every variable within its own tolerance tol_j (see below), i.e. it is a minimizer up to these tolerances.
- **Uniqueness.** The fitted vector `A`_k·zhat is unique; zhat itself is unique only if the free columns have full column rank (the pseudoinverse then takes the minimum-norm free part).
- **Working set.** `model.fixed` reports the final working set, i.e. the variables the method fixed at a bound (a logical vector over z), and `model.fixed_at` the pass at which each was fixed (0 = free). It is not the set of binding bounds: with `C` = I₂, `b` = (2, 1) and bounds (0, 2), x = (2, 1) with no variable fixed. Count binding bounds from x and the bounds with an explicit tolerance.
- **Requirements.** Bounds require a diagonal (0/1) `Z`, and the coordinates excluded by `Z` (Z_jj = 0) must admit 0.

The algorithm in detail:

1. **Start** from a feasible point. A variable with an infinite side, or with lb < 0 < ub, is free at the point of [lb, ub] nearest to 0; any other variable is fixed at the bound nearest to 0. A variable with lo = hi is fixed throughout.
2. **Solve** the least-squares problem on the free columns F, with the fixed values v moved to the right-hand side: z_F = (U_kᵀ`A`_k,F)⁺ U_kᵀ(`b` − `A`_k,B v). The columns are expressed in the orthonormal basis U_k of the range of `A`_k, which is exact (`A`_k = U_k Σ_k V_kᵀ) and keeps rounding noise outside that range out of the reduced problem; z_F is refined once in the rows of `A`_k (see *Iterative refinement* above). If z_F lies within the bounds up to tol_b, it is accepted after clipping, except that a variable whose clipping changes a row of `A`_k z by more than its rounding level, |a_ij|·|z_j − bound| > e_i(z) for a row i, is fixed at that bound and the free problem is solved again (see *Rounding levels* below); otherwise, the method steps toward z_F up to the first blocking bound, fixes the blocking variables and repeats 2.
3. **Check** the KKT conditions with the column-weighted gradient g_j = a_jᵀ(`A`_k z − `b`) / w_j, where a_j is column j of `A`_k and w_j = ‖a_j‖₂ / max_k ‖a_k‖₂ (w_j = 1 for a zero column). A variable at its lower bound with g_j < −f_j, or at its upper bound with g_j > f_j, could improve the fit by moving into the interior: the one with the largest violation is released, and the method returns to 2; f_j = (|`A`_k|ᵀe(z))_j / w_j is the rounding level of g_j, made up of the rounding levels e_i(z) of its own rows, so that a small variable next to large ones is released in its own scale.
4. **Verify** the full KKT conditions: |g_j| ≤ tol_j for the free variables, g_j ≥ −tol_j at a lower and g_j ≤ tol_j at an upper bound. The largest violation is reported in `model.status.kkt_error` (without bounds, the unweighted max_j |a_jᵀ(`A`_k zhat0 − `b`)|).

Each pass of 2 and 3 counts against `'iteration_limit'`. Details of the steps:

- **Reduced pseudoinverse.** The pseudoinverse of step 2 uses only a machine-precision cutoff, max(size)·eps relative to its own largest singular value, not to σ_max of `A`: with `A` = [[1, 10⁻⁸], [0, 0]], `b` = (1, 0) and x₁ fixed at 0 (`'bounds', [0 0; 0 Inf]`), the remaining column (singular value 10⁻⁸) belongs to the retained direction, and x₂ = 10⁸ fits `b` exactly.
- **Column weights.** The weight w_j makes the check of step 3 independent of the units of a single column: with `C` = [1, −10⁻⁹], `b` = −1 and 0 ≤ x ≤ 10¹², the raw gradient of x₂ at (0, 0) is only 10⁻⁹, yet x₂ = 10⁹ fits `b` exactly.
- **Rounding levels.** e_i(z) = 10·eps·((n_i + 1)·(|`A`_k|·|z| + |`b`|)_i + (|`A`_k|·σ(z))_i), plus 30·eps·(|U_k|·Σ_k·|V_k|ᵀ·|z|)_i if singular values were discarded, is the rounding level of row i (n_i: the coefficients of row i above the rounding noise; σ_j(z): the size of z_j in its largest row, max_i (|`A`_k|·|z| + |`b`|)_i / |a_ij| over the coefficients above sqrt(eps) of the largest of column j). A cell of a zero total, whose own rows have terms 0, is 0 only to the rounding of its other rows, which the term (|`A`_k|·σ(z))_i allows for (without it, the 2×2 table with the totals (0, 5.5) by row and by column and x ≥ 0 ended *'not converged'* in pyclsp with a KKT error of 1.1·10⁻¹⁵).
- **Release threshold.** A normwise rounding level, 10·eps·‖a_j‖₂·(‖|`A`_k|·|z|‖₂ + ‖`b`‖₂) / w_j, is ≈ 4.4 for x = 1, y = 10¹⁵ with 0 ≤ x ≤ 2, which exceeds the violation 1 of x at its bound 0: mclspl2 1.0.1 returned zhat = (0, 10¹⁵) with ρ = 1 instead of 0.
- **Clipping.** A clipped variable left free would leave the others off their optimum: with the rows x₁ = −1, x₂ = 1, x₁ + x₂ = 0, x₃ = 10⁸ and x ≥ 0, mclspl2 1.0.1 returned x₂ = 1 and ρ = 1.414 instead of 0.5 and ρ = 1.225, *'converged'*.
- **Fallback.** A repeated free set (a cycle) ends with *'converged'* if the point passes the verification of 4. A cycle at a point that fails it, `'iteration_limit'` passes or a failed verification lead to the fallback: as in Stata's `clspl2`, the active set is continued from the last feasible point for at most 10·n further passes (n the number of columns of `A`) with Bland's rule (the first violated variable is released) and verified in the same way (*'bvls fallback'*, with a warning; rclsp solves a bounded least-squares problem by CVXR here, pyclsp calls scipy's `lsq_linear(method = "bvls")`). If the continuation fails as well, the last feasible point is kept (*'not converged: \<reason\>'*, with a warning).

The two tolerances follow the scale of the problem, componentwise:

- **Bound tolerance**, one per variable: tol_b,j = `tolerance`·min_i (|`A`_k|·|z| + |`b`|)_i / |a_ij| at the least-squares step (a_ij ≠ 0), i.e. `tolerance` times the size of z_j in its smallest row (0 for a variable in no row; with `'scale', true`, in u = D⁻¹z), at least the rounding level of its rows, min_i e_i(z) / |a_ij|. One tolerance for every variable (1.0.1: `tolerance`·max|`b`| / max|`A`·`Z`|) accepted a least-squares step that crossed the bound of a cell of 1 next to a cell of 10¹⁵ by up to 1.5·10⁷, and clipped it there. It has no floor of 1, so the bounded first step does not depend on the units of the data.
- **KKT tolerances**, one per variable: tol_j = max(`tolerance`·(|`A`_k|ᵀ(|`A`_k|·|z| + |`b`|))_j / w_j, f_j), i.e. relative to the magnitude of the terms of g_j, with the rounding level f_j as a floor. A single tolerance in the scale of the largest gradient (1.0.1: tol_g = `tolerance`·min(max(1, ‖`A`_kᵀ`b`‖_∞), ‖`A`_k‖_F·‖`b`‖₂)) hid the violation of a small variable next to large ones: with row totals, column totals and a known diagonal all equal to (10⁸, 1, 1, 1) and bounds (0, 2·10⁸), which exclude no feasible table, the three unit cells were returned as 0 (ρ = 3 instead of 0), with *'converged'* and *'optimal'*, and `C` = I₂, `b` = (10⁸, 1) with bounds (0, 2·10⁸) gave zhat = (10⁸, 0). Rescaling `C` and `b` by a common factor does not change the result, and a tighter `tolerance` is enforced on the free variables as well. The tolerances are per variable, not per row: if the rows of one variable differ in scale by more than about 10⁵, the residual of its small rows can stay below the tolerance of g_j, and Step 1 can stop short of the minimizer without a warning. Blocks of rows with no variable in common are solved apart when their scales differ ([Connected Blocks](#connected-blocks-and-row-scales)); within a block, rows whose scales differ by more than 10¹² are reported with a warning. For a consistent system, divide the rows of `C`, `S`, `M` and `b` by their norms.

zhat0 equals the Bott–Duffin form (`Z`·`A`ᵀ`A`·`Z`)⁺`Z`·`A`ᵀ`b` with the cutoff squared on its eigenvalues, but does not square the condition number of `A`·`Z`. The same numeric cutoff on the eigenvalues would discard more: for `A` = diag(1, 10⁻⁵), `b` = (1, 1) and τ = 10⁻⁸, the SVD gives (1, 10⁵), whereas 10⁻⁸ on the eigenvalues gives (1, 0).

#### Residual-Sign Refinement (r > 1)

If `r` > 1 and the problem has model rows, Step 1 is repeated with

```text
Q = diag(−sign(e_M)),   e_M = b_M − M x,
```

which moves the misfit of the model rows into the residual slacks y_res.

- **When it acts.** Only if e_M ≠ 0, i.e. when the model rows cannot be fitted exactly together with the constraint rows; in a consistent system, the estimate equals that of `r` = 1. The signs of the residual slacks do not affect x, because y_res is unrestricted.
- **What it changes.** For `Z` = I and nonzero residuals in all model rows, (x, y) minimizes ‖x‖² + ‖y‖² + ‖`b`_M − `M`x‖² subject to `C`x + `S`y = `b`_C (if these rows are consistent): the constraint rows are then met exactly, and x is a Ridge-type compromise rather than the least-squares fit of `M` ([Example 7](#7-residual-sign-refinement-r--1)).
- **What the statistics refer to.** `nrmse` and `residual` refer to the augmented system and may be close to 0; `nrmse_partial` and `r2_partial` still measure `b`_M − `M`x.
- **Stopping.** Entries of e_M with |e_i| ≤ `tolerance`·(|`b`_M| + |`M`|·|x|)_i, in the terms of their own row, count as exact zeros (1.0.1: `tolerance`·max(‖`b`‖₂, ‖`M`x‖₂), which zeroed the misfit of a small row next to large ones and left its residual sign out of `Q`), so rounding noise does not trigger the iteration; a residual that is zero in exact arithmetic but computed as rounding noise in a row whose own terms are of that order takes a sign ([Limitations](#limitations)). It stops when the NRMSE changes by less than `tolerance` (or is *Inf* twice in a row, i.e. sd(`b`) = 0), after `r` iterations or once the iterations exceed `'iteration_limit'` (at most `'iteration_limit'` + 1); `model.r` reports the iterations performed and `model.r_max` the requested number.
- **Reproducibility.** `Q` is appended anew by every fit to `A` without `Q` (the stored `A_base`), so a fit with `r` = 1 after one with `r` = 3 equals a fresh fit with `r` = 1.

### Step 2: Convex Correction

If `'final', true` (the default), Step 2 computes, at α = 1 (the only value of mclspl2),

```text
w*  = A_k zhat,   zhat ∈ argmin ‖b − A_k z‖₂   subject to   lb ≤ z ≤ ub   (Step 1)
ρ   = ‖b − w*‖₂
z*  = argmin ‖z − z_a‖₂²   subject to   A_k z = w*,   lb ≤ z ≤ ub
```

with the anchor z_a = `model.zhat0` (which equals `model.zhat` without bounds). w* is unique: it is the projection of `b` onto the convex set {`A`_k z : lb ≤ z ≤ ub}, equal to `A`_k`A`_k⁺`b` without bounds. Step 2 thus "corrects only the correctable deviance": in a consistent, unbounded system, `A`_k z = w* coincides with `A`z = `b`. Since `A`_k vanishes outside the range of `Z`, zhat0, zhat and z are projected onto that range (the coordinates with Z_jj = 0 of a diagonal `Z` are set to exactly 0; the fit is unchanged).

**ρ and `residual`.** ρ (`model.rho`) is the smallest residual norm of the *retained* system `A`_k under the bounds, i.e. within the numerical range of `A` (singular values above `rcond`). `model.residual` = ‖`b` − `A`z‖₂ uses the *original* `A`; it equals ρ (up to solver accuracy) unless singular values were discarded. Two consequences follow:

- a fit can be *'optimal'* with ρ > 0, in an inconsistent system ([Example 4](#4-step-2-ρ-residual-and-status)) or when `rcond` discarded a direction needed for an exact solution ([Example 8](#8-truncation-of-small-singular-values-rcond));
- ρ = 0 means feasibility within the numerical rank, not that `A`z = `b` holds exactly. With `C` = diag(1, 10⁻⁹), `b` = (1, 0) and 1 ≤ x₂ ≤ 2, the default cutoff discards 10⁻⁹, and the fit is *'optimal'* with x = (1, 1), ρ = 0 and `residual` = 10⁻⁹.

Properties of the program:

- it is always feasible, since zhat satisfies its constraints;
- its objective is strictly convex, so z* is unique;
- the residual ‖`b` − `A`_k z*‖₂ = ρ is that of Step 1: Step 2 only selects among the equally well-fitting solutions;
- for `Z` = I, z* is the minimum-norm solution among all (bounded) least-squares solutions, since zᵀ·zhat0 is constant on {z : `A`_k z = w*};
- without active `'bounds'` or `'slack_sign'` and with a diagonal `Z`, zhat already satisfies `A`_k z = w* and is the anchor, so z* = zhat, in consistent and inconsistent systems alike (the anchor is returned without the Newton method). Step 2 changes the estimate only when bounds or signed slacks are present.

**α = 1 only.** mclspl2 accepts only α = 1 (`'alpha'` empty or 1; other values raise an `mclspl2:input` error): z* is then unique and, for `Z` = I, the minimum-norm (bounded) least-squares solution, which needs no tuning. The Lasso (α = 0), the Elastic Net (0 < α < 1) and the cross-validation of α (`cv_alpha()` in pyclsp) need a convex solver: use [mclsp](https://github.com/econcz/mclsp) (Optimization Toolbox), [CLSPModels.jl](https://github.com/econcz/CLSPModels.jl), pyclsp or rclsp.

#### Solver and Verification

In brief: Step 2 returns the anchor without a solver if it is already feasible; otherwise, the program is solved by a dual semismooth Newton method, and its solution is verified, polished (see *Polish* and *Exact polish*) and replaced by zhat (with a warning) if it fails.

Every tolerance of a row or a variable is componentwise and follows the units of `C` and `b`: a row is held to its own terms (|`A`_k|·|z| + |w*|)_i and a variable to its own size, each with an absolute floor equal to the rounding error of the quantity computed, so that a small row or variable is checked in its own scale next to large ones. The floor of row i is fl_i = 10·eps·(|`A`_k|·σ)_i, plus 30·eps·(|U_k|·Σ_k·|V_k|ᵀ·|z|)_i if singular values were discarded (the noise of a truncated `A`_k), where σ_j = max_i (|`A`_k|·|zhat| + |w*|)_i / |a_ij| (over the coefficients above sqrt(eps) of the largest of their column; 0 in no row) is the size of z_j in its largest row: zhat, a least-squares solution, is rounded at about eps·σ_j. A floor in the scale of the largest rows instead accepts small rows missed by up to that floor (30·eps·‖`b`‖₂ is 55 at ‖`b`‖₂ = 8.2·10¹⁵). Two checks of the whole point remain normwise; they can only reject a point and use s_u = ‖zhat‖_∞ (else ‖zhat0‖_∞; 1 if all are 0), the scale of the unknowns: the error in the units of z (an unknown along a small singular value has no size of its own) and the objective. With `'scale', true`, all are taken in u = D⁻¹z.

- **Feasible anchor.** The clipped anchor is returned without a solver if three conditions hold: every component of z_a lies within `tolerance`·|z_a,j| of its bounds (plus the rounding of z_a = `A`_k⁺`b`, 30·eps·(|V_k|·Σ_k⁻¹·|U_k|ᵀ·|`b`|)_j); the error of the clipped anchor in the units of z, ‖`A`_k⁺(`A`_k z − w*)‖₂, is ≤ `tolerance`·s_u; and every row satisfies |`A`_k z − w*|_i ≤ (`tolerance` + 30·eps)·(|`A`_k|·|z| + |w*|)_i + fl_i, each in its own terms. `status.final` is then *'optimal'* and `status.solver` *'none (anchor feasible)'*.

  The check of each row matters next to large rows: for x + y = 0, y + z = 1, t = 10⁸ and x ≥ 0, the clipped anchor (0, 1/3, 2/3, 10⁸) misses the first row by 100 %, but by only 1/3 normwise, next to 10⁸, while zhat = (0, 0, 1, 10⁸) is exact (mclspl2 1.0.1 returned (0, 1/3, 2/3, 10⁸), *'optimal'*); with a floor of 30·eps·‖`b`‖₂ for every row, the clipped anchor (4.6, 4, 2.3, 2.3) missed the rows x₁ + 2x₂ + x₃ + x₄ = 23 and 2(x₂ + x₃ + x₄) = 23 next to x₅ + 2x₆ + 2x₇ = 8.2·10¹⁵ (0 ≤ x₂ ≤ 4, x₃, …, x₇ ≥ 0) by 5.8, instead of z* = (7.5, 4, 3.75, 3.75).

  An anchor that the bounds leave unchanged has objective 0, so it is the unique minimizer. If clipping moves the anchor (each component by at most `tolerance` times its own size, plus its rounding), the returned point is optimal only within these tolerances; a component clipped by more is passed to the solver. Step 2 is thus exact without bounds and whenever the bounds do not cut off the anchor.
- **The clipped anchor is checked as well.** With `C` = [10⁸, 1], `b` = 1 and x₁ = 0, z_a ≈ (10⁻⁸, 10⁻¹⁶) is within the tolerance of the bound, but clipping x₁ to 0 removes 10⁸·10⁻⁸ = 1 from the fit, so the anchor is not used. If the anchor is not feasible and the canonical system has no rows or no columns, the clipped anchor is the exact minimizer and is returned with *'none (no equality rows)'*.
- **Solver.** Otherwise, the program is solved exactly by a dual semismooth Newton method (`status.solver` = *'dual Newton (MATLAB)'*; rclsp and pyclsp use OSQP via CVXR and CVXPY, retried with Clarabel). It is solved in the correction y = (u − u_hat)/s_d from the bounded Step 1 fit u_hat (zhat in u), which meets every row (`A`_k u_hat = w*), with s_d = min(‖u_hat − u_a‖∞, s_u) (u_a: the anchor in u): the equality rows become V_kᵀy = 0 in the orthonormal basis V_k of the row space of `A`_k, so that the errors scale with the correction, not with the largest unknown or row.
  - The dual function of the bounded projection is maximized by a regularized Newton direction (B_F·B_Fᵀ + μ·I)⁻¹F on the free set, μ = min(1, ‖F‖/s₀), a line search for the maximizer of the dual along this direction (a bisection over the breakpoints of its piecewise-linear derivative, with the exact curvature on the final piece; breakpoints of components of Bᵀd within the rounding of the product, |(Bᵀd)ᵢ| ≤ 8·eps·‖Bᵀd‖, are ignored, so that the search is exact only on the pieces between the breakpoints it keeps and can step past a genuine nearby breakpoint; if it finds no maximizer, the trial step is t = 1) and a backtracking that halves the step until it passes an Armijo test or a rounding guard (a smaller ‖F‖ with the dual lower by no more than its rounding), at most down to 10⁻¹⁰ of the first trial and only while λ still changes, with the gradient direction as the fallback; if neither direction gives an accepted step, the iterations stop. Near the solution, and if the multipliers stall in floating point, the program is solved in the primal on the identified face and kept if it meets the rows and the KKT conditions of the face (a degenerate bound makes B_F·B_Fᵀ singular).
  - The method stops as *'optimal'* when ‖F‖ ≤ 10⁻¹² (in the units of the correction) and every row of `A`_k z = w* is met within 10⁻¹² of its own terms plus its floor fl_i and the rounding of the dual's own computation; an exit at ‖F‖ ≤ 10⁻⁶ is *'optimal_inaccurate'* and left to the verification below.
  - The bounds are not scaled (as for OSQP), so that the tolerance of each variable is t_j = sqrt(`tolerance`)·max(|u_hat_j|, s_d), its own size. The program is solved twice: with the exact bounds and with each bound relaxed by 10⁻¹⁰·max(|u_hat_j|, s_d), the accuracy that rclsp and pyclsp ask of OSQP (`eps_abs` = `eps_rel` = 10⁻¹⁰, in the units of the correction) times the size of the variable (not for lo = hi or for the variables held at a bound by their row, see below), since OSQP returns points that cross a bound within it. Where a bound blocks a direction only by rounding (two columns equal up to 10⁻¹¹ with a variable at its bound), the exact minimizer is zhat and the relaxed one that of rclsp. The relaxed point is kept only if it crosses no bound by more than sqrt(eps) times its move, s_d·‖y‖∞, and, clipped, verified and polished like the other, has an objective lower by more than the tolerance of the comparison with zhat, or if the exact one fails.
- **Variables held by their rows.** If a row's target w*_i lies within the rounding of its own terms, 30·eps·(|`A`_k|·|u_hat| + |w*|)_i, plus its part on the coefficients counted as rounding noise (plus its floor fl_i), of the smallest (or largest) value that the row can take over the bounds, counting only its coefficients above sqrt(eps) times its largest one, every variable with such a coefficient must lie at the bound that attains it, e.g. every cell of a zero total with x ≥ 0. A solver value within t_j of that bound is set to it.
- **Verification.** Each solution is checked, every condition in its own terms:
  - each variable crosses its bounds by at most t_j = sqrt(`tolerance`)·max(|u_hat_j|, s_d), and the point is then clipped to the bounds;
  - every row satisfies |`A`_k z − w*|_i ≤ sqrt(`tolerance`)·(|`A`_k|·|z| + |w*|)_i + fl_i (after the polishes below);
  - the error in the units of z, ‖`A`_k⁺(`A`_k z − w*)‖₂, is ≤ tol_v = sqrt(`tolerance`)·s_u (≈ 1.2·10⁻⁴·s_u by default), since along a small singular value σ a large error δ in z changes `A`_k z by only σ·δ;
  - its objective does not exceed that of zhat, which is feasible for the program, by more than sqrt(`tolerance`)·max(f(zhat), `tolerance`·(s_u + s_u²)), where f(·) is the objective value; a larger objective shows that the method stopped at a feasible but not minimal point.

  ‖`A`_k z − w*‖₂ is not compared with a tolerance in the scale of the largest rows (1.0.1: tol_ve = sqrt(`tolerance`)·f, f ≈ ‖`b`‖₂): it does not see a small row missed by 100 %. If the method fails or its solution fails the verification, z = zhat, which meets every row, is returned with a warning stating the reason (`status.final` = *'fallback: \<reason\>'*). The row and z-units checks are applied once more to the returned z on every path (solver, polish and feasible anchor), so `status.final` is never *'optimal'* with a row unmet in these terms or ‖`A`_k⁺(`A`_k z − w*)‖₂ > tol_v (*'fallback: final verification failed: …'* otherwise).
- **Reported errors.** `status.tol_v` reports tol_v (the solution space, units of z); the rows are checked in their own terms (units of `b`), so that `status.eq_error` = ‖`A`_k z − w*‖₂ (in u with `'scale', true`) can exceed tol_v in a row with large terms. `status.bound_error` is the largest bound violation of the returned z. `status.retry` is always empty in mclspl2 (rclsp and pyclsp list the reasons of their solver retries there).

**Polish (α = 1).** A verified solution is polished on its active set (in u = D⁻¹z with `'scale', true`):

1. the variables within t_j of a finite bound (the signed slacks at 0 included) are fixed at the bound;
2. the remaining projection, min ‖z_F − z_a,F‖₂ subject to `A`_k[:, F] z_F = w* − `A`_k[:, ¬F] z_¬F, is solved exactly in the basis U_k;
3. the polished point is accepted only if each variable's bound violation is ≤ `tolerance`·max(|u_hat_j|, s_d), every row satisfies |`A`_k z − w*|_i ≤ `tolerance`·(|`A`_k|·|z| + |w*|)_i + fl_i, the KKT sign conditions hold for the fixed variables within the same tolerance (if the equality multipliers are not unique, a small linear program searches for multipliers with the correct signs) and its objective does not exceed that of the solution by more than the tolerance of the comparison with zhat. A point that fails the check of the rows has the variables that it fixed in its unmet rows released (not those with equal bounds, nor those whose coefficients in these rows are rounding noise) and is projected once more; then the variables that cross a bound by more than their tolerance are fixed again and those whose bound multipliers have the wrong sign are released, until a point is accepted or an active set repeats (at most 21 active sets per detection). A point reached by a release is accepted only if it meets every row and the sign conditions at the rounding level.

Otherwise, the active set is detected once more within the geometric mean of the two tolerances of each variable, and then within `tolerance`·max(|u_hat_j|, s_d). The check of each row matters when a small variable lies within t_j of its bound next to large ones: fixing it leaves a small row unmet by 100 % (in rclsp 3.0.1, whose polish was checked normwise, a 2×2 table with row totals (10⁸ + 1, 10⁷), column totals (1, 1.1·10⁸) and x ≥ 0 was returned with the column total 1 fitted as 0).

**Exact polish.** With a diagonal `Z`, the polished solution is replaced by the exact minimizer of the Step 2 program, found by a primal active-set method started from it: every variable is free or fixed at a bound (or at its anchor value), the equality problem on the free variables is solved through the pseudoinverse of their columns of `A`_k (its rows and its part along their null space separately, each refined twice), a variable that reaches a bound is fixed there, and the fixed variable whose optimality condition is violated most is released, until all of them hold (if the multipliers are not unique, a small linear program shifts them). Every tolerance is that of its own terms: a row is met within 10·eps·(n_i + 1)·(|`A`_k|·|u| + |w*|)_i plus its floor fl_i; a variable lies on a bound within the rounding of its own value plus the largest move that keeps each of its rows within its tolerance; an optimality condition holds within the rounding of its own terms. The polished point is accepted only if it meets every row in these terms and ‖`A`_k⁺(`A`_k z − w*)‖₂ ≤ tol_v, and its objective does not exceed that of the polished solution by more than the tolerance of the comparison with zhat; otherwise, or if the method does not converge (a repeated active set, also under Bland's rule), the previous solution is kept. With `C` = [[1, 1, 0, 1], [0, 1, 1, 0]], `b` = (S + 27, 54 − S), −20 ≤ x₂ ≤ 70, x₄ ≤ 0 and S = 10¹⁰, the polish on the active set fixed x₂ at its bound −20 in rclsp 3.0.1; the exact polish returns 27.

The small linear programs of both polishes are solved by a dense bounded-variable two-phase simplex method (rclsp and pyclsp use HiGHS). `status.polish` reports the outcome (`true` if a polished point was accepted, else `false`; `[]` if Step 2 is skipped). `true` means that the point passed these checks, each row in its own terms plus its floor; it does not guarantee that every small total is met: in a connected block whose rows differ in scale by more than 10¹² ([Connected Blocks](#connected-blocks-and-row-scales)), a small row is met only to the rounding of the large ones. Neither polish is applied to a feasible anchor, which is already exact. When |z_a| exceeds |z| by about 1/eps, the result is optimal only on its face (a limit of double precision).

### Connected Blocks and Row Scales

The rows of `A`·`Z` and its unknowns form connected blocks: two rows belong to one block if a chain of exact nonzero coefficients joins them (e.g. the totals of one table; two tables with no cell in common are two blocks). The blocks share no unknown, so the least-squares problem of Step 1 and the program of Step 2 separate into one problem per block, but a joint computation mixes them at the rounding level of the largest ones: with `C` = I₂, `b` = (1, 10¹⁵) and 0 ≤ x₁ ≤ 2, mclspl2 1.0.1 returned zhat = (0, 10¹⁵) with ρ = 1.

- **Split.** With `r` = 1 (or without `M` rows) and a diagonal `Z`, the blocks are found from the exact nonzeros of `A`·`Z` (no threshold). If their scales differ by more than 10⁶ (the scale of a block is its largest row term |b_i| + (|`A`|·|c|)_i, with c the point of the bounds nearest 0, and a block of scale 0 differs from any other), each block is solved as a model of its own: Step 1 and Step 2, with all their tolerances at its own scales, but with the singular-value cutoff of the whole model (`rcond`·σ_max of `A`·`Z`), so that the split changes the computation, not the estimator. Otherwise (similar scales, one block, a non-diagonal `Z`, or `r` > 1 with `M` rows), the model is solved whole.
- **Assembly.** `zhat0`, `zhat`, `z`, `fixed` and `fixed_at` are assembled from the blocks; an unknown in no row takes its anchor 0 clipped to its bounds (the exact minimizer), and a zero row adds b_i² to ρ² (see *Exact zero rows* in [Step 1](#step-1-pseudoinverse-estimate)). `rank` adds up, `sv_discarded` joins the discarded values of the blocks, padded with zeros to min(m, n) − `rank` values, and ρ = sqrt(Σ ρ_k² + Σ b_i²). The statuses are combined: `step1` is the first one other than *'converged'*, `final` the first fallback (else *'optimal_inaccurate'* if a block has it, else *'optimal'*), `solver` the solvers that ran, joined by ", " (else the first *'none (…)'*), `retry` the retries joined by "; ", `polish` `true` if every block that ran a solver was polished, and `tol_v` and `kkt_error` the largest; `residual`, `bound_error` and `eq_error` (sqrt(Σ eq_error²)) are those of the whole model.
- **Supported range.** Within a connected block, every tolerance is componentwise, but the SVD, the least-squares solves and the dual Newton method mix its rows at about eps times the largest of them. A row is therefore met to its own terms only while the row scales (|`A`|·|zhat| + |`b`|)_i of its block differ by at most 10¹² (eps·10¹² ≈ 2·10⁻⁴ of the small rows' terms); a row whose terms are rounding noise (e.g. a zero total of cells at 0) does not count. Beyond that, a warning says that the small rows may be inaccurate, and *'optimal'* or `status.polish` `true` do not guarantee that they are met. The limit has a margin: in external tests of pyclsp, the first failures appeared at about 5·10¹⁴.

### Diagnostics

All diagnostics below are heuristic: none of them has a demonstrated statistical coverage or significance level.

- **Condition numbers.** `kappaC` = κ(C_canon), where C_canon = [`C` `S` 0] are the constraint rows of `A`; `kappaB` = κ(`A`·C_canon⁺); `kappaA` = κ(`A`). κ = σ_max / σ_min over the singular values σ > `cond_tolerance`·σ_max (default 1e-14), which keeps the results reproducible across platforms. They are computed from `A` itself and do not depend on `rcond`.
- **Goodness of fit.** NRMSE = ‖`b` − `A`z‖₂ / (√N·sd(`b`)), with N the number of rows of `A` and the population standard deviation; `nrmse_partial` and `r2_partial` = 1 − ‖`b`_M − `M`x‖² / ‖`b`_M − mean(`b`_M)‖² use the model rows only. A zero standard deviation yields `Inf` (NRMSE) or `NaN` (R²); both partial statistics are `NaN` without model rows.
- **RMSA and correlogram.** The total root mean square alignment of the constraint rows c_i of C_canon is RMSA = sqrt(2 / (k(k−1)) · Σ_{i<j} cos²(c_i, c_j)), and the row-wise one RMSA_i = sqrt(1 / (k−1) · Σ_{j≠i} cos²(c_i, c_j)). `clspl2_corr` deletes each constraint row in turn, refits the model with the fitted settings and reports the changes of κ, NRMSE and the norms of zhat, z and x (k refits, which can be slow).

  Refits whose Step 1 did not converge or whose Step 2 fell back to zhat are counted in `model.rmsa_failures` and reported by one summary warning after the loop; the same applies to the refits of `clspl2_ttest(model, 'simulate', true)` (`failures` in its result).
- **t-test.** `clspl2_ttest` builds a sample of `sample_size` NRMSE values under H₀ and runs a one-sample t-test of H₀: *mean of the sampled NRMSE = observed NRMSE*, t = (NRMSE − mean) / (sd/√B), df = B − 1, where B = `sample_size`. `p_one_left` = P(T ≤ t) and `p_one_right` = P(T ≥ t) are the tail probabilities of the t statistic, each computed directly (1 − P(T ≤ t) is 0 for a large t), and `p_two_sided` = 2·P(T ≥ |t|).
  - The bootstrap (default) resamples the fitted residuals with replacement. Their expected sum of squares equals the observed one, so the null mean is close to the observed NRMSE by construction: the test checks the resampling variability, not the goodness of fit.
  - The simulation (`'simulate', true`) replaces `b` (or only `b`_M, with `'partial', true`) by draws from a standard normal, a uniform (on (−1, 1)) or a Laplace distribution (scale 1) and re-estimates the model with the fitted settings; it tests whether the observed NRMSE equals the mean NRMSE of a pure-noise right-hand side.
  - The test compares the observed value with the mean of the sampled values, not with their spread. Its denominator sd/√B is the Monte Carlo standard error, which shrinks as `sample_size` grows, so any nonzero difference becomes significant with enough draws, whereas a zero difference does not tend to significance; finite-sample p-values need not decrease monotonically with `sample_size`. The p-values are therefore descriptive.
- **Sensitivity bands.** z ∓ |z|·κ(`A`)·‖`b` − `A`z‖₂ / ‖`b`‖₂ (and the corresponding parts for x and y) are a condition-weighted measure of sensitivity. They have zero width for exact fits or zero components, are unbounded (`-Inf`, `Inf`) for `b` = 0 and imply no statistical coverage.

## Examples

Each example below is self-contained; the output shown was produced by running it with mclspl2 1.1.2 (MATLAB R2026b, macOS arm64; MATLAB R2025b gives the same output). In GNU Octave, replace `round(x, n)`, which has no digits argument there, by `round(x * 10^n) / 10^n`.

Examples 2, 4, 7–9 and 11 use no random data and reproduce the output of the corresponding pyclsp examples (2, 4, 8, 9, 10 and 12; pyclsp's Example 6, the cross-validation of α, has no counterpart at α = 1). The random data of the others are drawn with MATLAB's `rng` and `randn`, so they differ from those of pyclsp, rclsp and CLSPModels.jl.

### 1. Quick Example: CMLS (RP)

```matlab
% CMLS (RP), based on known stationary points and curvature signs of
% y = D*x + e, x to be estimated

rng(123456789);

% sample (dataset): a cubic trend on an ordered grid
% number of observations in D
k      = 100;
% known value f(1), the sum of coefficients
c      = 3;
% ordered grid, t_1 < ... < t_k
t      = linspace(-1, 1, k)';
D      = [ones(k, 1), t, t.^2, t.^3];               % D = [1, t, t^2, t^3]
b_true = [2; -3; 0; 4];                             % f(t) = 2 - 3t + 4t^3
% known stationary points, f'(t_s) = 0
t_s    = [-0.5; 0.5];
% y_t = D*b_true + e_t, e ~ N(0, 0.5^2)
y      = D * b_true + 0.5 * randn(k, 1);

% model
% c, zeros (curvature rows and stationary points), values of y_t
b      = [c; zeros(k, 1); zeros(2, 1); y];
C      = [ones(1, 4);                               % a row of ones, f(1)
          % the 2nd derivatives f''(t_i)
          zeros(k, 2), 2 * ones(k, 1), 6 * t;
          % the 1st derivatives f'(t_s)
          zeros(2, 1), ones(2, 1), 2 * t_s, 3 * t_s.^2];
S      = [zeros(1, k);                              % a zero vector
          % S_ii = +1: f''(t_i) <= 0 (t_i < 0),
          % S_ii = -1: f''(t_i) >= 0 (t_i > 0)
          diag(-sign(t));
          zeros(2, k)];                             % a zero matrix
% a solution without refinement (r = 1)
% s >= 0: the curvature rows are inequalities
model  = clspl2('problem', 'cmls', 'b', b, 'C', C, 'S', S, 'M', D, ...
                'r', 1, ...
                'slack_sign', true);

% results
x      = model.x(:);
fprintf('true beta (x_M):    %s\n', mat2str(b_true', 4));
fprintf('beta hat (x_M hat): %s\n', mat2str(round(x', 4)));
fprintf('f(1) = sum of beta hat (c = 3 in the first row of C): %.4f\n', sum(x));
fprintf('f''(t_s) at t_s = -0.5, 0.5: %s\n', ...
        mat2str(round((C(end-1:end, :) * x)', 4)));
fprintf('share of points with the known sign of f''''(t_i): %.4f\n', ...
        mean(sign(C(2:k+1, :) * x) == sign(t)));
clspl2_summary(model)

[res, model] = clspl2_ttest(model, 'sample_size', 30, 'seed', 123456789, ...
                            'partial', true);
fprintf(['bootstrap, NRMSE_partial: nrmse = %.4f, mean_null = %.4f, ', ...
         'p_two_sided = %.4g\n'], ...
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

The model rows are the 100 observations; the constraint rows carry the prior information: f(1) = 3 (the row of ones), the signs of the curvature f''(t_i) (negative for t_i < 0, positive for t_i > 0) and the stationary points f'(±0.5) = 0. Like all rows of `A`, the constraint rows are fitted in least squares together with the observations rather than imposed (f(1) = 2.9270, f'(t_s) = (0.0364, −0.1563)).

With `'slack_sign', true`, the curvature rows are inequalities: a row whose sign holds is free, since its slack takes up the gap, and a violated row becomes a least-squares row with its slack fixed at 0 (here, all points have the known sign, so no slack is fixed). Without `slack_sign`, the slacks are free, and the curvature rows have no effect (Example 3).

### 2. AP (TM) with Non-Negativity Bounds

```matlab
% AP (TM), based on known row and column sums of X (3 x 3), X to be estimated

% model
m       = 3; p = 3;                                 % dimensions of X
b       = [1 10 10, ...                             % row sums
           1 10 10];                                % column sums
model_u = clspl2('problem', 'ap', 'b', b, 'm', m, 'p', p);     % x unbounded
model_b = clspl2('problem', 'ap', 'b', b, 'm', m, 'p', p, ...
                 'bounds', [0 Inf]);                % x >= 0

% results
disp('X hat (unbounded):');
disp(round(model_u.x, 4));
disp('X hat (''bounds'', [0 Inf]):');
disp(round(model_b.x, 4));
fprintf('fixed components of z: %s at pass %s\n', ...
        mat2str(find(model_b.fixed)'), ...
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
% constant, regressor ~ N(0,1)
D      = [ones(k, 1), randn(k, 1)];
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
    fprintf('%s: beta hat = %s, sum = %.4f, s = %.4f, kappaA = %.1f\n', ...
            cases{q, 1}, mat2str(round(model.x(:)', 4)), sum(model.x(:)), ...
            model.y(1), model.kappaA);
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
% constant, regressors ~ N(0,1)
D      = [ones(k, 1), randn(k, 2)];
b_true = [1; 0.7; 0.3];
y      = D * b_true + 0.5 * randn(k, 1);

% model
C      = [0 1 1                                     % beta_2 + beta_3 = 1
          1 1 0                                     % beta_1 + beta_2 = 1.7
          % beta_1 + beta_2 + beta_3 = 2
          1 1 1];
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

% includes RMSA after clspl2_corr
clspl2_summary(model)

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

The constraint rows are least-squares rows, so the estimate does not satisfy the restrictions exactly (`C * beta hat`). `clspl2_corr` refits the model without each constraint row in turn, returns the correlogram with the total RMSA and adds the RMSA block to `clspl2_summary`; `'threshold', 0.7` limits the output to the rows with RMSA_i ≥ 0.7.

The bootstrap t-tests have null means close to the observed values by construction; the simulated tests compare the observed NRMSE_partial with the one obtained when `b`_M is noise (by default, N(0, 1); `'distribution', 'uniform'`: uniform on (−1, 1); `'laplace'`: the Laplace distribution with scale 1).

### 6. Subspace Restriction with `'Z'`

```matlab
% Linear regression with 4 regressors, the 4th coefficient excluded by a
% diagonal Z

rng(3);

% sample (dataset)
k       = 30;                                       % number of observations
% constant, regressors ~ N(0,1)
D       = [ones(k, 1), randn(k, 3)];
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
    fprintf('%s: x = %s, rank = %d, residual = %.4f, inverse = %s\n', ...
            labels{q}, mat2str(round(models{q}.x(:)', 4)), models{q}.rank, ...
            models{q}.residual, s.inverse);
end
fprintf('OLS on columns 1-3  : x = %s\n', mat2str(round(ols', 4)));
```

Output:

```text
Z = I               : x = [1.0239 0.6207 -0.5245 -0.0288], rank = 4, residual = 1.0352, inverse = Moore-Penrose
Z = diag(1, 1, 1, 0): x = [1.0282 0.6171 -0.5206 0], rank = 3, residual = 1.0473, inverse = Bott-Duffin
OLS on columns 1-3  : x = [1.0282 0.6171 -0.5206]
```

A diagonal `Z` with `Z`_jj = 0 excludes component j of z from the estimation: x_4 is exactly 0, the effective rank drops from 4 to 3 and the other coefficients equal the ordinary least-squares estimate without the fourth column.

### 7. Residual-Sign Refinement (`'r'` > 1)

```matlab
% General problem: the constraint row x_1 + x_2 = 1 conflicts with the model
% rows x_1 = 1, x_2 = 2

C      = [1 1];                                     % x_1 + x_2 = 1
M      = eye(2);                                    % x_1 = 1, x_2 = 2
b      = [1; 1; 2];
for r = [1, 3, 10]
    model = clspl2('C', C, 'M', M, 'b', b, 'r', r);
    fprintf('r = %-2d: iterations = %d, x = %s, y_res = %s, C*x = %.4f\n', ...
            r, model.r, mat2str(round(model.x(:)', 4)), ...
            mat2str(round(model.y(:)', 4)), C * model.x(:));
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

With `r` = 1, all three rows are fitted in least squares, and the constraint row is not met (`C*x` = 1.6667). With `r` > 1, the residual slacks `Q` absorb the misfit of the model rows: the constraint row is met exactly, `nrmse` of the augmented system is 0 and `nrmse_partial` of the model rows increases. The iteration stops after 3 iterations, when the NRMSE no longer changes, also for `r` = 10 (`model.r`).

### 8. Truncation of Small Singular Values: `'rcond'`

```matlab
% General problem with two nearly collinear constraint rows
% (singular values ~ 2 and 5e-7)

C      = [1 1
          1 1 + 1e-6];
b      = [2; 2.001];
% cutoff sqrt(max(size(A))*eps), 1e-4*sigma_max
cases  = {'default', false; '1e-4   ', 1e-4};
for q = 1:2
    model = clspl2('C', C, 'b', b, 'rcond', cases{q, 2});
    fprintf('rcond = %s: rank = %d, sv_discarded = %s, x = %s\n', ...
            cases{q, 1}, model.rank, mat2str(model.sv_discarded(:)', 6), ...
            mat2str(round(model.x(:)', 4)));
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
% AP (TM) 4x4 with grouped totals: sums of row pairs (i = 2) and column pairs
% (j = 2)

b      = [10; 20;                                   % sums of rows 1-2 and 3-4
          % sums of columns 1-2 and 3-4
          12; 20];
model  = clspl2('problem', 'ap', 'm', 4, 'p', 4, 'i', 2, 'j', 2, 'b', b);
fprintf('C rows x columns: %s\n', mat2str(model.C_idx));
disp('X hat (grouped totals, unbounded):')
disp(round(model.x, 4))

% AP (TM) 3x3 with x >= 0: a zero diagonal as soft model rows vs. exact zeros
% via bounds
b       = [10; 1; 1;                                % row sums
           10; 1; 1];                               % column sums
model_s = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'b', b, 'bounds', [0 Inf], ...
                 'zero_diagonal', true);            % soft x_kk = 0
lohi    = repmat([0 Inf], 9, 1);
lohi([1 5 9], 2) = 0;                               % exact x_kk = 0
model_h = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'b', b, 'bounds', lohi);
labels  = {'zero_diagonal = true', 'bounds lo = hi = 0  '};
models  = {model_s, model_h};
for q = 1:2
    fprintf('%s:\n', labels{q});
    disp(round(models{q}.x, 4))
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(models{q}.x, 2)', 4)), ...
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
% CMLS (RP) with non-negative coefficients and a (soft) sum of 1, followed by
% the results

rng(11);

% sample (dataset)
k       = 25;                                       % number of observations
D       = randn(k, 3);                              % regressors ~ N(0,1)
y       = D * [0.7; 0.4; -0.1] + 0.1 * randn(k, 1);

% model
model   = clspl2('problem', 'cmls', 'C', ones(1, 3), 'M', D, ...
                 'b', [1; y], 'bounds', [0 Inf]);

% results
% final estimate (x part of z)
fprintf('x     : %s\n', mat2str(round(model.x(:)', 4)));
fprintf('zhat  : %s\n', mat2str(round(model.zhat(:)', 4)));   % Step 1 (bounded)
% Step 1 (unbounded), the anchor
fprintf('zhat0 : %s\n', mat2str(round(model.zhat0(:)', 4)));
% components of z at a bound
fprintf('fixed : %s at pass %s\n', mat2str(find(model.fixed)'), ...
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
  polish       true
  tol_v        8.4e-05
  kkt_error    3.3e-15
  bound_error  0.0e+00
  eq_error     0.0e+00
```

| Field | Meaning |
|---|---|
| `x` | final estimate of the unknowns, the first n components of `z` (an `m` × `p` matrix for AP (TM) problems); the slacks are in `y` |
| `zhat` | Step 1 estimate; with `bounds` or `slack_sign`, a bounded least-squares minimizer on `A`_k (here equal to `x`: with full column rank, the bounded least-squares minimizer is unique, so Step 2 has no other solution to choose) |
| `zhat0` | unbounded Step 1 estimate `A`_k⁺`b`, the anchor of Step 2 (here, it violates the bound: −0.0838) |
| `fixed`, `fixed_at` | components of z in the final working set of Step 1 (a logical vector), and the pass at which they were fixed (0 = free); the working set is not the set of binding bounds, since a free component can also end at a bound |
| `rho` | ‖`b` − w*‖₂, the smallest residual of the retained system `A`_k under the bounds (`NaN` if `'final', false`); ρ = 0 means feasibility within the numerical rank |
| `residual` | ‖`b` − `A`z‖₂ of the returned z with the original `A` (equal to `rho` unless singular values were discarded) |
| `rank` | effective rank of `A`·`Z` (the rank of `A`_k), out of the number of columns of `A` |
| `status.step1` | *'converged'*, *'bvls fallback'* (the active set was continued with Bland's rule after a failure and then converged) or *'not converged: \<reason\>'* (the last feasible point was kept) |
| `status.rho` | source of w*: *'pinv'* (no bounds), *'bvls'* (bounds) or *'skipped'* (`'final', false`) |
| `status.final` | status of Step 2: *'optimal'* (a verified dual Newton solution or a feasible anchor), *'optimal_inaccurate'* (the dual Newton method stopped at ‖F‖ ≤ 10⁻⁶ and its solution passed the verification), *'fallback: \<reason\>'* (z = zhat) or *'skipped'* |
| `status.solver` | Step 2 solver actually used (*'dual Newton (MATLAB)'*; *'none (anchor feasible)'* if the feasible anchor was returned without a solver, *'none (no equality rows)'* for a system without rows or columns; of a split model, the solvers that ran) |
| `status.retry` | the reasons of the retries of Step 2, separated by "; " (always empty in mclspl2, which has no solver retries) |
| `status.polish` | `true` if a polished point (on the active set or by the exact polish) passed the checks of every row in its own terms, else `false` (`[]` if Step 2 is skipped) |
| `status.tol_v` | solution-space tolerance sqrt(`tolerance`)·s_u of Step 2 (s_u: the scale of the unknowns, see [Step 2](#step-2-convex-correction)); the rows and bounds are checked in their own terms |
| `status.kkt_error` | largest column-weighted KKT violation of zhat on `A`_k (each variable within its own tolerance tol_j on convergence; see Step 1); without bounds, the unweighted max\|`A`_kᵀ(`A`_k zhat − `b`)\| |
| `status.scale` | whether the columns were scaled (`'scale', true`; `kkt_error` and `eq_error` are then computed in u = D⁻¹z) |
| `status.bound_error`, `status.eq_error` | largest bound violation of the returned z, and ‖`A`_k z − w*‖₂ |

Values at the level of rounding errors (`kkt_error`, `eq_error`) differ across platforms.

A fit is usable as intended if `status.step1` is *'converged'* or *'bvls fallback'* and `status.final` does not start with *'fallback'*. This is the check applied to the refits of `clspl2_corr` and `clspl2_ttest(model, 'simulate', true)`.

### 11. Column Scaling: `'scale'`

```matlab
% General problem: one budget row whose columns differ in magnitude by a
% factor of 1000

C      = [1000 1];                                  % 1000*x_1 + x_2 = 1000
% (two goods priced 1000 and 1)
b      = 1000;
for sc = [false, true]
    model = clspl2('C', C, 'b', b, 'scale', sc);
    x     = model.x(:)';
    fprintf(['scale = %d: x = %s, C_j*x_j = %s, residual = %.1e, ', ...
             'status.scale = %d\n'], ...
            sc, mat2str(round(x, 6)), mat2str(round(C .* x, 4)), ...
            model.residual, model.status.scale);
end

% with bounds: at most 300 units of good 2
for sc = [false, true]
    model = clspl2('C', C, 'b', b, 'bounds', [0 Inf; 0 300], 'scale', sc);
    x     = model.x(:)';
    fprintf(['scale = %d, 0 <= x_2 <= 300: x = %s, C_j*x_j = %s, ', ...
             'final = %s\n'], ...
            sc, mat2str(round(x, 6)), mat2str(round(C .* x, 4)), ...
            model.status.final);
end
```

Output:

```text
scale = 0: x = [0.999999 0.001], C_j*x_j = [999.999 0.001], residual = 0.0e+00, status.scale = 0
scale = 1: x = [0.5 500], C_j*x_j = [500 500], residual = 0.0e+00, status.scale = 1
scale = 0, 0 <= x_2 <= 300: x = [0.999999 0.001], C_j*x_j = [999.999 0.001], final = optimal
scale = 1, 0 <= x_2 <= 300: x = [0.7 300], C_j*x_j = [700 300], final = optimal
```

Both estimates fit the row exactly; they differ in which of the many exact solutions is chosen. The minimum-norm solution uses almost only the column with the large coefficient, since a small x_1 already contributes a lot to the row. With `'scale', true`, the columns of `A`·`Z` are equilibrated to unit norm and the minimum norm is taken in the scaled variables, so that the two goods contribute equally (500 each); the bounds are rescaled with the columns and enforced exactly (x_2 ≤ 300: 700 and 300). Scaling changes the estimate only where the problem leaves a choice, and it requires a diagonal (0/1) `Z`.

## User Reference

The help texts (`help clspl2`, `help clspl2_solve`, `help clspl2_corr`, `help clspl2_ttest`, `help clspl2_summary`) contain complete descriptions of the functions, their options, expected input formats and output structures.

For cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance` times the largest singular value. The condition numbers do not use `rcond`.

### Estimator: `clspl2` and `clspl2_solve`

```matlab
model = clspl2('problem', '', 'C', [], 'S', [], 'M', [], 'b', B, ...
               'm', [], 'p', [], 'i', 1, 'j', 1, ...
               'zero_diagonal', false, 'r', 1, 'Z', [], ...
               'rcond', [], 'tolerance', [], 'iteration_limit', [], ...
               'final', [], 'alpha', [], 'cond_tolerance', [], ...
               'bounds', [], 'slack_sign', [], 'scale', [])
model = clspl2_solve(model, 'Name', Value, ...)
```

`clspl2` solves the Convex Least Squares Programming (CLSP) problem and returns the fitted model as a struct; `clspl2_solve` refits an existing model with the same options. The options are name-value pairs and correspond by name to the arguments of `CLSP().solve()` in pyclsp and of `clsp()` in rclsp. `[]` keeps the default (in `clspl2_solve`, the stored value, except for `r` and `cond_tolerance`; see below).

This function performs a two-step estimation:<br>
(1) a pseudoinverse-based solution using either the Moore–Penrose or Bott–Duffin inverse, optionally iterated for refinement and, if `'bounds'` or `'slack_sign'` is set, computed by bounded-variable least squares;<br>
(2) a convex-programming correction using Ridge regularization at α = 1 (if enabled), solved exactly by a dual semismooth Newton method without toolboxes.

Please note that the rows of `C` are least-squares rows (soft), like the rows of `M`: in an inconsistent system, the fit of the `C` rows is traded off against the fit of the `M` rows. An individual row can still be met exactly when the system allows it.

Only `'bounds'` and the sign of the `S` slacks (`'slack_sign'`) are enforced exactly; a signed slack does not make its row a hard equality or inequality. A hard-constraint mode (`C`x + `S`y = `b`_C imposed exactly) is not implemented. See [How CLSP Works](#how-clsp-works) for the mathematical details.

**Options:**

`'problem'` : *char*, default = `''`<br>
    Structural template for the construction of `A`: *"ap"* or *"tm"* (allocation or tabular matrix problem), *"cmls"* or *"rp"* (constrained-model least squares, requires both `C` and `M`) or anything else (general problem with user-defined `C` and/or `M`). The type is recognized by a substring of the lower-cased string.

`'C'`, `'S'`, `'M'` : *numeric matrix* or `[]`<br>
    Blocks of the design matrix `A` = [`C` | `S`; `M` | `Q`]. For AP, `C` is built from `m`, `p`, `i` and `j`, and the known values are specified in `M`; a supplied `C` with `m`·`p` columns is appended below the row and column sums. A scalar `C` or `M` is read as a 1 × 1 matrix.

`'b'` : *numeric vector*<br>
    Right-hand side, one entry per row of `A` (for AP: the row sums, the column sums, the rows of a supplied `C` and the rows of `M`; the zeros of `zero_diagonal` are appended automatically). Required for a new specification; in a refit, a new `b` replaces the stored one.

`'m'`, `'p'` : *integer* or `[]`<br>
    Dimensions of X ∈ ℝ^{m×p}, relevant for AP. `x` is the row-major vectorization of X and is returned as an `m` × `p` matrix. In other problems, they only set the shape of `x`: `m`·`p` (or `m` or `p` alone, a divisor) must match the number of columns of `C` and `M`, and both must be positive whole numbers (else an `mclspl2:input` error).

`'i'`, `'j'` : *integer*, default = *1*<br>
    Grouping sizes of the row and column sums in AP: each row-sum row covers `i` consecutive rows of X, each column-sum row `j` consecutive columns; `m` and `p` must be divisible by `i` and `j`.

`'zero_diagonal'` : *logical*, default = `false`<br>
    If `true`, adds the model rows x_kk = 0 for the diagonal of X in AP. They are least-squares rows, appended to `M` and `b`_M in this order; no row is merged or removed, so a known diagonal cell in `M` and its row x_kk = 0 are both fitted. For an exact zero, use `bounds` with lo = hi = 0 for these cells.

`'r'` : *integer*, default = *1*<br>
    Number of refinement iterations of Step 1 (≥ 1; used only if `M` rows are present). For `r` > 1, the slack block `Q` is set to diag(−sign(e_M)), where e_M = `b`_M − `M`x is the model-row residual; its entries with |e_i| ≤ `tolerance`·(|`b`_M| + |`M`|·|x|)_i, within the terms of their own row, count as exact zeros (see [Residual-Sign Refinement](#residual-sign-refinement-r--1)). With `r` > 1 and `M` rows, the connected blocks are not solved apart.

`'Z'` : *numeric matrix* or `[]`<br>
    A symmetric idempotent matrix (projector) of size (n + s) × (n + s) that defines the subspace of the Bott–Duffin inverse. If `[]`, the identity is used (Moore–Penrose). With `bounds`, `slack_sign` or `scale`, `Z` must be diagonal (0/1).

`'rcond'` : *numeric*, *logical* or `[]`, default = `[]`<br>
    Relative cutoff on the singular values of `A`·`Z` that defines `A`_k, used in Step 1, for w* and ρ and in the constraint of Step 2. `false` (the initial value, used for `[]`): sqrt(max(size(`A`))·eps); `true`: `tolerance`; a number: the given cutoff, finite and in [0, 1). `NaN`, `Inf`, a negative value or a value ≥ 1 (which would discard every singular value) raise an `mclspl2:input` error.

`'tolerance'` : *numeric* or `[]`, default = `[]` (sqrt(eps))<br>
    Convergence tolerance of the NRMSE change between refinement iterations. It also scales, componentwise, the rounding threshold of e_M, the bound and KKT tolerances of the bounded Step 1 (in the terms of each variable's rows), the tolerances of the feasible anchor, of the variables and rows of Step 2 (sqrt(`tolerance`) of each row's terms and of each variable's size) and its polishes, and the error in the units of z, tol_v = sqrt(`tolerance`)·s_u; it is the tolerance of the check of `Z`. It must be a finite positive number (else an `mclspl2:input` error).

`'iteration_limit'` : *integer* or `[]`, default = `[]` (*50*)<br>
    Limit of the refinement loop (`r` > 1), which stops as soon as the number of iterations exceeds `iteration_limit`. With `bounds` or `slack_sign`, also the number of passes of the bounded Step 1 (in each refinement iteration) after which the active set is continued with Bland's rule for at most 10·n further passes, n the number of columns of `A` (*'bvls fallback'*, as in Stata's `clspl2`). A positive whole number; values above 2³¹ − 1 are stored at that limit.

`'final'` : *logical* or `[]`, default = `[]` (`true`)<br>
    If `true`, the convex program of Step 2 is solved (see [Step 2](#step-2-convex-correction)): `z` minimizes the L2 distance to `zhat0` subject to `A`_k`z` = w*, the `bounds` and `slack_sign`. A feasible anchor is returned without the Newton method; a Newton solution is verified (every row and bound in its own terms, the error in the units of z and the objective) and polished. On failure, `z` = `zhat` is returned with a warning.

`'alpha'` : *numeric* or `[]`, default = `[]` (*1*)<br>
    The weight of Step 2. mclspl2 solves Step 2 at α = 1 (Tikhonov regularization or Ridge, L2 norm) only, so `'alpha'` must be empty or 1 (else an `mclspl2:input` error). For the Lasso (α = 0) or the Elastic Net (0 < α < 1), use [mclsp](https://github.com/econcz/mclsp).

`'cond_tolerance'` : *numeric* or `[]`, default = `[]` (*1e-14*)<br>
    Relative singular-value cutoff of the condition numbers, a finite number in [0, 1); the condition numbers do not use `rcond`.

`'bounds'` : `[]`, *[lo hi]* or *an n × 2 matrix*, default = `[]`<br>
    Bounds on the variables `x`, enforced in Step 1 by bounded-variable least squares on `A`_k (see [Bounds and Signed Slacks](#bounds-and-signed-slacks-bounded-variable-least-squares)) and imposed as constraints in Step 2. One of: `[]` (no bounds); `[lo hi]` (the same bounds for all `x`); an n × 2 matrix with one pair per `x` variable, i.e. per column shared by `C` and `M`. ±`Inf` denotes an unbounded side, and `[-Inf Inf]` gives the same results as no bounds; lo ≤ hi is required, and `NaN`, lo = `Inf` and hi = `-Inf` (which admit no finite value) are rejected, as is a complex endpoint ("bounds must be real, not complex.").<br>
    The bounds apply to x only (the slacks are restricted by `slack_sign`) and require a diagonal (0/1) `Z`. The coordinates excluded by `Z` (`Z`_jj = 0) are 0 in Step 1, so their bounds must admit 0 (lo ≤ 0 ≤ hi), otherwise an `mclspl2:input` error is raised.

`'slack_sign'` : *logical* or `[]`, default = `[]` (`false`)<br>
    If `true`, the slack variables of the `S` block must be ≥ 0, i.e. S_ii = +1 encodes ≤ and S_ii = −1 encodes ≥ (enforced like `bounds`, which requires a diagonal (0/1) `Z`). The constraint rows remain least-squares rows: a row is fitted exactly on its feasible side and in least squares on its infeasible side (see Example 3). The residual slacks (`Q`) are never constrained.

`'scale'` : *logical* or `[]`, default = `[]` (`false`)<br>
    If `true`, the columns of `A`·`Z` are equilibrated: both steps are solved for `A`·`Z`·D, D = diag(1/‖(`A`·`Z`)_j‖₂) (1 for zero columns), in the variables u = D⁻¹`z` (with the bounds divided accordingly), and `z` = D·u is returned.<br>
    `rcond`, `rank` and `sv_discarded` then refer to the singular values of `A`·`Z`·D, and the minimum-norm selection (`zhat0`, Step 2) and the Step 2 norms are taken in u, i.e. in ‖D⁻¹`z`‖₂, so that the estimate of an underdetermined problem can differ from the unscaled one. Requires a diagonal (0/1) `Z`. The setting is stored and used by the diagnostic refits. See [Limitations](#limitations).

In `clspl2_solve`, the settings `final`, `rcond`, `tolerance`, `iteration_limit`, `Z`, `bounds`, `slack_sign` and `scale` keep their stored values if not given, whereas `r` and `cond_tolerance` return to their defaults (1 and 1e-14). Without `'C'`, `'M'` and (`'m'`, `'p'`), the stored specification (`A_base`, i.e. `A` without `Q`) is reused, with a new `'b'` if given.

The settings, `r` (as `r_max`), `cond_tolerance` and the fit specification (`problem`, `C`, `S`, `M`, `m`, `p`, `i`, `j`, `zero_diagonal`, stored in `spec`) are kept in the model. The refits of `clspl2_corr` and of `clspl2_ttest` with `'simulate'` reuse the settings, `r_max` and `cond_tolerance` with the stored `A_base`.

**Errors and warnings:**<br>
An error with the identifier `mclspl2:input` is raised for malformed or inconsistent inputs (see [Errors](#errors-mclspl2input)), including complex or non-numeric data, malformed `'bounds'`, unknown options and flags that are not a single `true`/`false`.

A warning with the identifier `mclspl2:warn` is issued in four cases: the bounded Step 1 needs the fallback (it is then continued with Bland's rule); it does not converge (the last feasible estimate is kept); the rows of a connected block differ in scale by more than 10¹²; or Step 2 falls back to `zhat`. The outcome is recorded in `model.status`.

### The Model Struct

The model returned by `clspl2` is a struct; its fields have the names of the attributes of the pyclsp class:

| Field | Content |
|---|---|
| `A`, `A_base` | design matrix [`C` `S` 0; `M` 0 `Q`], where `Q` is empty (`r` = 1) or diag(−sign(e_M)) (`r` > 1), and the same matrix without `Q`, from which every refit starts |
| `spec` | inputs of the fit specification (a struct): `problem`, `C`, `S`, `M`, `m`, `p`, `i`, `j`, `zero_diagonal` |
| `C_idx`, `S_idx` | size [rows columns] of the `C` block, and the column range [first last] (1-based) of the `S` block in `A` (empty if last < first) |
| `b`, `Z` | right-hand side and projector |
| `rcond`, `tolerance`, `cond_tolerance`, `iteration_limit`, `final`, `alpha`, `bounds`, `slack_sign`, `scale` | settings of the fit (`bounds` as supplied, `cond_tolerance` `[]` for the default) |
| `x_lb`, `x_ub` | normalized lower and upper bounds on `x` (−`Inf`/`Inf` if unbounded) |
| `zhat`, `zhat0` | Step 1 estimate and the unbounded Step 1 estimate `A`_k⁺`b` (for the final `Q` if `r` > 1), the anchor of Step 2 |
| `r`, `r_max` | number of refinement iterations performed and requested |
| `rank`, `sv_discarded` | effective rank of `A`·`Z` (of `A`·`Z`·D with `'scale', true`) and the singular values at or below the cutoff, padded with zeros to min(m, n) − `rank` values for the exact zero rows (empty if none; of a split model, the sum of the blocks' ranks and their discarded values) |
| `fixed`, `fixed_at` | logical vector over `z` of the final working set of the bounded Step 1 (the components the active-set method fixed at a bound), and the pass at which each was fixed (0 = free); it is not the set of binding bounds, since a free component can also end at a bound |
| `z`, `x`, `y` | final solution (equal to `zhat` if Step 2 is disabled or falls back), its variable part (`m` × `p` matrix or column vector) and its slack part (the `S` slacks followed by the residual slacks of `Q`) |
| `rho` | ‖`b` − w*‖₂, the smallest residual norm of the retained system `A`_k under the bounds, including b_i² of the exact zero rows (`NaN` if `'final', false`); ρ = 0 means feasibility within the numerical rank |
| `residual` | ‖`b` − `A``z`‖₂ of the returned `z` with the original `A` (the norms and statistics are computed without overflow or underflow) |
| `status` | struct: `step1`, `rho`, `final`, `solver`, `retry`, `polish`, `tol_v`, `kkt_error`, `bound_error`, `eq_error`, `scale` (see Example 10; `solver` and `retry` are empty, `polish` is `[]` and `tol_v` and `eq_error` are `NaN` if Step 2 is skipped) |
| `kappaC`, `kappaB`, `kappaA` | spectral condition numbers of C_canon, of `A`·C_canon⁺ and of `A` (cutoff `cond_tolerance`) |
| `nrmse`, `nrmse_partial`, `r2_partial` | NRMSE of the full system, NRMSE and R² of the `M` block (`NaN` without `M` rows) |
| `z_lower`, `z_upper`, `x_lower`, `x_upper`, `y_lower`, `y_upper` | heuristic condition-weighted sensitivity bands, `z` ∓ \|`z`\|·κ(`A`)·‖`b` − `A``z`‖₂ / ‖`b`‖₂ (−`Inf`/`Inf` for `b` = 0); no statistical coverage is implied |
| `seed` | random seed of the Monte Carlo and bootstrap diagnostics (*123456789*), with which MATLAB's `rng` is seeded for every call |
| `rmsa`, `rmsa_i`, …, `rmsa_failures`, `nrmse_ttest`, `nrmse_ttest_failures` | results of the diagnostics, stored in the model returned by `clspl2_corr` and `clspl2_ttest` |

### Correlogram: `clspl2_corr`

```matlab
[res, model] = clspl2_corr(model, 'reset', false, 'threshold', 0)
```

Computes the structural correlogram of the CLSP constraint part: a row-deletion sensitivity analysis on the canonical constraint matrix C_canon = [`C` `S` 0]. It evaluates the marginal effect of each constraint row on numerical stability, angular alignment and estimator sensitivity.

For each row i of C_canon, it computes the Root Mean Square Alignment RMSA_i with all other rows, the changes in the condition numbers κ(`C`), κ(`B`) and κ(`A`) when row i is deleted, and the changes in `nrmse` and in the norms of `zhat`, `z` and `x`. Each deletion is followed by a refit with the fitted settings (`final`, `alpha`, `r`, `rcond`, `Z`, `tolerance`, `iteration_limit`, `bounds`, `slack_sign`, `scale`, `cond_tolerance`), i.e. k refits for k constraint rows (a single constraint row leaves a refit without constraint rows).

Warnings of the individual refits are silenced. The refits whose Step 1 did not converge or whose Step 2 fell back to `zhat` are counted and reported by one summary warning with their count and reasons.

The values are stored in the returned `model` and reused unless `'reset'` is `true` or the model was refitted. `'threshold'` must be a finite number; the default 0 keeps every row with a defined RMSA_i (none for k < 2, where `constraint` is empty), and a positive value keeps the constraints with RMSA_i >= `threshold`.

**Returns** a struct `res`: `constraint` (1-based indices), `rmsa_i`, `rmsa_dkappaC`, `rmsa_dkappaB`, `rmsa_dkappaA`, `rmsa_dnrmse`, `rmsa_dzhat`, `rmsa_dz`, `rmsa_dx` (per-row values), `rmsa` (total RMSA) and `failures` (number of failed refits), and the `model` with these values stored (MATLAB structs are values: keep the second output to keep them).

### t-Test: `clspl2_ttest`

```matlab
[res, model] = clspl2_ttest(model, 'sample_size', 50, 'seed', [], ...
                            'distribution', 'normal', ...
                            'partial', false, 'simulate', false)
```

Performs bootstrap or Monte Carlo t-tests on the NRMSE statistic. It either (a) resamples residuals by a nonparametric bootstrap to generate an empirical NRMSE sample, or (b) generates synthetic right-hand sides `b` from a given distribution and re-estimates the model with the fitted settings. It then runs a one-sample t-test of whether the mean of the resampled or simulated NRMSE values equals the observed NRMSE (see [Diagnostics](#diagnostics)).

`'sample_size'` is the size of the sample under H₀ (a whole number >= 2). `'seed'` overrides the stored seed (*123456789*); the generator is seeded with `rng(seed)` for every call and its previous state is restored afterward. `'distribution'` is used only if `'simulate'` is `true`: one of *'normal'* (default), *'uniform'* (on (−1, 1)) and *'laplace'* (scale 1). `'reset'` is accepted for API parity only, since the sample is recomputed on every call.

With `'partial', true`, the test is run on the partial NRMSE: during simulation, the C-block entries are preserved and the M-block entries are simulated; the bootstrap resamples the model-row residual e_M = `b`_M − `M`x. Without `M` rows, a warning is issued and the full NRMSE is used. The sample is stored in `model.nrmse_ttest`.

**Returns** a struct `res`: `p_one_left` (the left tail P(T ≤ t) of the t statistic, T ~ t(B − 1)), `p_one_right` (the right tail P(T ≥ t), computed directly, so that it is small but positive for a large t), `p_two_sided` (2·P(T ≥ |t|)), `nrmse` (observed value), `mean_null`, `std_null` and `failures` (number of failed refits, 0 for the bootstrap), and the `model` with the sample stored. The p-values are heuristic and descriptive, since the denominator is the Monte Carlo standard error.

The p-values are `NaN` (with one warning) if the observed NRMSE or the null sample is not finite (sd(`b`) = 0, or sd(`b`_M) = 0 for `'partial', true`; `mean_null` and `std_null` are then `NaN` for a non-finite null sample) or if the null sample has zero variance. An `mclspl2:input` error is raised for an invalid `'sample_size'`, `'distribution'` or `'seed'`.

### Summary: `clspl2_summary`

```matlab
clspl2_summary(model)
s = clspl2_summary(model)
```

Without an output, `clspl2_summary` prints the tables of Examples 1 and 5: *Estimator Configuration* (including *Bounds (x)*, *Slack sign (S >= 0)*, *Column scaling* and *Fixed variables*), *Numerical Stability* (including `rank`, and the RMSA block after `clspl2_corr`) and *Goodness of Fit*.

With an output, it returns these values as a struct instead: `inverse` (*'Moore-Penrose'* if `Z` = I within `tolerance`, else *'Bott-Duffin'*), `r`, `r_max`, `tolerance`, `final`, `alpha`, `x_bounds` (*'none'*, *'[lo, hi]'* or the ranges of the lower and upper bounds), `slack_sign`, `scale`, `n_fixed` (number of components of z in the final working set of Step 1), `kappaC`, `kappaB`, `kappaA`, `rank`, `rho`, `residual`, `status`, `rmsa`, the `rmsa_*` values and the bands reduced to min, max, mean and sd (`NaN` values omitted), `r2_partial`, `nrmse`, `nrmse_partial` and `seed`.

### Errors and Warnings: `mclspl2:input`, `mclspl2:warn`

Invalid inputs raise an error with the identifier `mclspl2:input` (the counterpart of pyclsp's *CLSPError* and rclsp's `clspError`), which can be caught selectively with `try … catch err, if ~strcmp(err.identifier, 'mclspl2:input'), rethrow(err); end, … end`. A numerical step that does not reach its target issues a warning with the identifier `mclspl2:warn` (see [Warnings and Troubleshooting](#warnings-and-troubleshooting)).

## Warnings and Troubleshooting

mclspl2 reports problems in two ways. Invalid inputs raise an error with the identifier `mclspl2:input`. A numerical step that does not reach its target issues a warning with the identifier `mclspl2:warn`, and the result is still returned. The fallback is recorded in `model.status` (see Example 10), which is the reliable way to check a fit programmatically.

`warning('off', 'mclspl2:warn')` silences these warnings, and `warning('error', 'mclspl2:warn')` turns them into errors. `clspl2_corr` and `clspl2_ttest` with `'simulate'` silence the warnings of their individual refits and issue one summary warning instead.

### Warnings of `clspl2` and `clspl2_solve`

| Warning | Meaning | What to do |
|---|---|---|
| Bounded least-squares active set did not converge (*reason*); the active set was continued with Bland's rule (*N* passes) | The active-set method of the bounded Step 1 cycled at a point that failed the KKT verification (*cycle*), reached `'iteration_limit'` passes (*iteration_limit*) or its solution failed the KKT verification (*KKT error …, … times its componentwise tolerance*). It was continued from the last feasible point with Bland's rule (as in Stata's `clspl2`, the counterpart of the solver-based fallbacks of rclsp and pyclsp), converged after *N* passes and passed the same verification; `status.step1` = *'bvls fallback'*. | Usually nothing: the result is a verified bounded least-squares solution. If it occurs often, check the scaling of the columns (`'scale', true`, see [Limitations](#limitations)) or, for *iteration_limit*, increase `'iteration_limit'`. |
| Bounded least-squares active set did not converge (*reason*[; continued with Bland's rule: no verified point]); the last feasible estimate is kept | The active-set method and, if it was reached, its continuation failed. zhat is the last feasible point: it satisfies the bounds but is not a verified minimizer; `status.step1` = *'not converged: \<reason\>'*, and `status.kkt_error` gives its KKT violation. Step 2 is still run, but its target w* is then not the bounded least-squares fit. | Do not use the estimate as a least-squares solution. Equilibrate the columns with `'scale', true` (or rescale the columns of `C`, `S` and `M` and the bounds yourself), or discard near-null directions with a larger `'rcond'` (Example 8). |
| the rows of a connected block of A differ in scale by a factor of … (> 1e+12): its small rows are met only to the rounding of its large ones, and their fit may be inaccurate | In a connected block of `A`_k, the row scales (\|`A`\|·\|zhat\| + \|`b`\|)_i differ by more than the supported range, 10¹² ([Connected Blocks](#connected-blocks-and-row-scales)): the SVD, the least-squares solves and the dual Newton method meet the small rows only to about eps times the large ones. The result is still returned, also as *'optimal'* with `status.polish` `true`. | Check the small rows of the block (`model.b - model.A * model.z`). Measure the large and the small quantities in units closer to each other, or model them as separate blocks (no unknown in common), which are solved apart. |
| Step 2 failed (*reason*); falling back to zhat | Step 2 was not accepted: the dual Newton method did not converge (*dual Newton did not converge (\|\|V_k'\*y\|\|_2 = …)*) or its solution failed the verification (*verification failed: a bound is crossed by … times its tolerance*, *… \|\|A_k^+\*(A_k\*z - w\*)\|\|_2 = … > tol_v = …*, *… a row of A_k\*z = w\* is unmet by … times its tolerance* for a row missed in its own terms, or *objective … exceeds that of zhat, …*; *final verification failed: …* for the check of the returned z). z = zhat, `status.final` = *'fallback: \<reason\>'*, and `residual` is that of zhat. | The Step 1 estimate remains a (bounded) least-squares solution; only the selection of Step 2 is lost. Try `'scale', true`, or a larger `'rcond'` for a nearly rank-deficient system. Without active bounds or signed slacks and with a diagonal `Z`, Step 2 does not change zhat, and `'final', false` skips it. |

With sd(`b`) = 0, i.e. all entries of `b` (of `b`_M for R² and the partial NRMSE) exactly equal, `clspl2` issues no warning: NRMSE is `Inf`, R² is `NaN`, the p-values of `clspl2_ttest` are `NaN` (with a warning) and for `'r'` > 1 the iteration stops after the second iteration.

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
| corr() requires a fitted model. / ttest() requires a fitted model. / summary() requires a fitted model. / clspl2_solve() requires a CLSP model. | A diagnostic or a refit called with a struct that is not a fitted model of `clspl2`. |
| Matrix Z must be symmetric, idempotent and match the number of columns in A: …. | `'Z'` acts on all columns of `A` (x and the slacks of `S`), so it is (n + s) × (n + s). The message gives the expected and the actual shape, or says that a `Z` of the right shape is not symmetric and idempotent (within `tolerance`). |
| bounds must be empty, a [lo hi] pair, or an … x 2 (or 1 x 2) matrix of [lo hi] pairs with lo <= hi. | Malformed `'bounds'`, `NaN`, lo > hi, lo = `Inf` or hi = `-Inf` (which admit no finite value). |
| bounds must be real, not complex. | A complex endpoint in `'bounds'` (also with a zero imaginary part), which would lose its imaginary part. |
| bounds require a diagonal (0/1) Z. / scale requires a diagonal (0/1) Z. | `'bounds'`, `'slack_sign'` or `'scale'` combined with a non-diagonal `'Z'`. |
| bounds conflict with Z: a coordinate excluded by Z (Z_jj = 0) is 0, but its bounds exclude 0. | A coordinate excluded by `'Z'` must admit 0. |
| rcond must be empty, true, false or a finite number in [0, 1). / tolerance must be a finite positive number. / cond_tolerance must be empty or a finite number in [0, 1). | An invalid cutoff (e.g. `NaN`, which would discard every singular value) or tolerance. |
| … must be empty, true or false. / … must be true or false, got …. | A flag (`'final'`, `'slack_sign'`, `'scale'`, `'zero_diagonal'`, `'partial'`, `'simulate'`, `'reset'`) that is not a single logical or 0/1. |
| clsp: options must be name-value pairs. / clsp: unknown option '…'. / clsp: option names must be strings. | Malformed name-value arguments (the prefix names the function). |
| seed must be empty or an integer in [0, 2^32 - 1], got …. | A `'seed'` of the diagnostics outside the range of MATLAB's `rng`. |
| mclspl2 solves Step 2 at alpha = 1 (Ridge); alpha must be empty or 1. | An `'alpha'` other than 1; use mclsp for other values. |
| Pseudoinverse estimate zhat failed: SVD did not converge. | The SVD of `A`·`Z` failed (rare for finite inputs). |
| Pseudoinverse estimate zhat failed. | The Step 1 estimate is not finite (e.g. by overflow for extremely large entries). |
| sample_size must be an integer >= 2, got …. / Unsupported distribution: …. | Invalid arguments of `clspl2_ttest`. |
| threshold must be a finite number. | A `'threshold'` of `clspl2_corr` that is not a finite real number. |

## Limitations

- **Soft constraint rows.** The rows of `C` are least-squares rows like those of `M`: in an inconsistent system, they are traded off against the model rows and are not met exactly (Examples 1, 5 and 9); an individual row can still be met exactly when the system allows it.

  A hard-constraint mode is not implemented. Exact restrictions are available only as `bounds` on x (box and sign restrictions, lo = hi to fix a value, Examples 2 and 9). A large row weight approximates a linear restriction at the cost of a larger κ(`A`) (Example 3). `r` > 1 meets the constraint rows exactly only under the conditions stated in [Residual-Sign Refinement](#residual-sign-refinement-r--1), by changing the estimator (Example 7).
- **Signed slacks are not hard inequalities.** `'slack_sign', true` restricts the sign of the slacks of `S`, so that an inequality row is free on its feasible side; on its infeasible side, it remains a least-squares row (Example 3).
- **Step 2 needs active bounds.** Without active `bounds` or `slack_sign` and with a diagonal `Z` (in particular `Z` = I), Step 2 returns zhat (the feasible anchor, without the Newton method), for consistent and inconsistent systems alike.
- **Numerical range.** All steps use `A`_k, so ρ, `rank` and the estimate depend on the cutoff `rcond`. A discarded singular value is treated as exactly zero, even if the full system has an exact solution, and ρ is the smallest residual only within the numerical range of `A` (Example 8). `kappaA` and the sensitivity bands are computed from `A` itself. The default cutoff sqrt(max(size(`A`))·eps) grows with the number of rows (exact zero rows do not count), so duplicating rows can discard a direction near the cutoff: `C` = diag(1, 2.5·10⁻⁸) with `b` = (1, 1) gives x = (1, 4·10⁷), but the same rows stacked twice give (1, 0). Pass a numeric `rcond` to compare fits of different sizes on the same numerical range.
- **Rows of very different scales.** Blocks of `A` with no unknown in common are solved apart when their scales differ by more than 10⁶, but within a connected block the rows are met to their own terms only while their scales (|`A`|·|zhat| + |`b`|)_i differ by at most 10¹² ([Connected Blocks](#connected-blocks-and-row-scales)). Beyond that, a warning is issued, and small rows (e.g. totals of 1 in a table with totals of 10¹⁴) may be inaccurate although the status is *'optimal'* and `status.polish` is `true`. Within the range, a variable whose own rows differ in scale by more than about 10⁵ can still stop short of its minimizer in Step 1 (see *KKT tolerances* in [Bounds and Signed Slacks](#bounds-and-signed-slacks-bounded-variable-least-squares)).
- **Ill-conditioning is reported, not removed.** A singular value above the cutoff is kept, and the estimate inherits its sensitivity: for `M` = diag(1, 10⁻⁶), changing b₂ from 10⁻⁶ to 2·10⁻⁶ changes x₂ from 1 to 2. `'rcond', 1e-5` discards that direction (x₂ = 0 in both cases) at the cost of a larger residual. Step 2 selects among solutions with the same fit and does not regularize this sensitivity away; `kappaA` and the sensitivity bands show it.
- **Which minimizer.** With bounds, Step 1 returns a bounded least-squares minimizer on `A`_k: its fitted vector is unique, but zhat itself is unique only if the free columns have full column rank. The minimum-norm (bounded) least-squares solution is obtained only by Step 2 with α = 1 and `Z` = I (exact up to rounding if `status.polish` is `true` or the anchor is feasible, within the supported range of row scales, otherwise within the tolerances of the verification).
- **Units and `r` > 1.** Multiplying `C`, `S`, `M` and `b` by a common factor leaves the estimate unchanged for `r` = 1 without `scale` and for any `r` with `'scale', true`, since the tolerances follow the scale of the problem. This was tested for factors from 10⁻¹² to 10⁴, and without `scale` up to 10⁹; before the bound tolerance of Step 1 and the rows of Step 2 followed the scale of `A`, a factor of 10⁹ changed the Step 1 estimate and one of 10⁶ the Step 2 estimate.

  For `r` > 1 and `'scale', false`, the estimate does depend on the units: the refinement block `Q` = diag(−sign(e_M)) has entries ±1 in any units, so the minimum-norm trade-off between x and the `Q` slacks depends on the units of `M` and `b` (for `C`, `M`, `b` multiplied by 10⁻⁹, x can change by the order of x itself). With `'scale', true`, the columns of `Q` are equilibrated like the others, and the estimate does not depend on a common factor.
- **r > 1 and rounding.** The signs of `Q` are taken from residuals that may be rounding noise: a residual e_i of a model row that is zero in exact arithmetic and computed as e.g. 10⁻¹⁴ in a row whose own terms are of that order (or exactly 0 in one implementation and rounding noise in another) is not covered by the relative cutoff of [Residual-Sign Refinement](#residual-sign-refinement-r--1) and takes a sign, so that its residual slack enters the next fit and can change x by the order of x itself. The rule is that of rclsp and pyclsp, which have no absolute floor either; different LAPACK and BLAS builds round differently, so `r` > 1 results can differ between MATLAB versions, platforms and implementations (on the parity sets of [MATLAB-Specific Differences](#matlab-specific-differences), 83 of the 702 fits with `r` > 1 differ from rclsp for this reason in MATLAB and 52 in GNU Octave, by up to the order of x, each traced to residual signs taken from residuals of at most 16·eps·max|`b`|). Compare `r` > 1 fits by `nrmse_partial` and the constraint rows, not by x, or use `r` = 1.
- **Solver paths with nearly dependent columns.** When the free columns of `A`_k are nearly dependent (e.g. two almost equal columns) and a bound blocks the near-null direction only by rounding, the exact minimizer of the Step 2 program and the point that OSQP returns within its tolerance (10⁻¹⁰, in the units of the correction) can differ by the order of x. mclspl2 solves the program twice, with exact and with relaxed bounds (see *Solver* in [Solver and Verification](#solver-and-verification)), and keeps the point of lower objective, as rclsp and pyclsp do; on ill-conditioned problems (σ_min/σ_max ≈ 10⁻¹¹ and below), rclsp, pyclsp, CLSPModels.jl, Stata's `clspl2` and mclspl2 can still return different points, all feasible within their tolerances (e.g. one of the 2694 fits of the parity sets, where rclsp, pyclsp and CLSPModels.jl also disagree with each other).
- **Scaling.** The tolerances are relative (to the terms of each row and of each gradient component (|`A`_k|ᵀ(|`A`_k|·|z| + |`b`|))_j, the size of each unknown, the scale s_u of the unknowns and σ_max), but by default the columns are not scaled. Columns of very different magnitude are hard for both steps: the bounded Step 1 may then fall back or not converge, and Step 2 may fall back to zhat. With `'scale', true` (or with columns rescaled to unit norm before the fit), such failures are rare.

  The fallbacks keep a feasible Step 1 estimate and are reported (see [Warnings and Troubleshooting](#warnings-and-troubleshooting)). If no singular values are discarded, scaling does not change the (bounded) least-squares fit, but it changes the minimum-norm selection of underdetermined problems, which is then made in the scaled variables (see `scale` in [`clspl2`](#estimator-clspl2-and-clspl2_solve)).
- **Heuristic diagnostics.** The t-tests compare the observed NRMSE with the mean of a resampled or simulated null sample (for the bootstrap, close to the observed value by construction); the sensitivity bands are condition-weighted heuristics without statistical coverage; the RMSA and the correlogram describe the geometry of the constraint rows and the effect of deleting them, not statistical significance. The diagnostic refits that failed are counted but still included (see [Diagnostics](#diagnostics)).
- **Dense linear algebra and problem size.** All matrices are dense MATLAB matrices (sparse inputs are converted), including the projector `Z` of size (n + s) × (n + s), which is stored also when it is the identity. Every fit computes an SVD of `A`·`Z` (in every refinement iteration), checks the idempotency of `Z` by the dense product `Z`·`Z`, solves the dual of Step 2 twice by Newton steps with dense linear algebra and polishes its solution by dense active-set methods and small dense linear programs. Time and memory therefore grow quickly with the number of unknowns; `clspl2_corr` (k refits) and `clspl2_ttest(model, 'simulate', true)` (`sample_size` refits) multiply the cost.

## MATLAB-Specific Differences

mclspl2 1.1.4 follows rclsp 3.1.0 and pyclsp 5.1.0 at α = 1 in its algorithm, defaults, statuses, warnings and errors. The differences are:

- **α = 1 only.** Step 2 is the minimum-norm (Ridge) correction. There is no Lasso or Elastic Net and no `cv_alpha` (they need a convex solver; see mclsp, CLSPModels.jl, pyclsp or rclsp); `'alpha'` must be empty or 1.
- **Step 2 solver.** The program is solved exactly by a dual semismooth Newton method (`status.solver` = *'dual Newton (MATLAB)'*) instead of OSQP with a Clarabel retry, in the same correction from zhat, twice (exact and relaxed bounds, the counterpart of OSQP's tolerance) and verified, polished and checked as in rclsp; `status.final` is *'optimal'* or, for an exit at ‖F‖ ≤ 10⁻⁶ that passes the verification, *'optimal_inaccurate'*. There are no solver retries, so `status.retry` is always empty, and no solver options (rclsp's `solver_args`, pyclsp's `solver_kwargs`), which the diagnostic refits would reuse.
- **BVLS fallback.** As in Stata's `clspl2`, the active set of the bounded Step 1 is continued with Bland's rule for at most 10·n further passes (*'bvls fallback'*) instead of a solver-based bounded least-squares fallback (CVXR in rclsp, scipy's `lsq_linear` in pyclsp); the main path is the same Lawson–Hanson/Stark–Parker method with the same componentwise tolerances, and its warnings name Bland's rule instead of "CVXR BVLS".
- **Polish LPs.** The small linear programs of the polishes are solved by a dense bounded-variable two-phase simplex method on the coefficients above 10⁻⁹ (as HiGHS treats smaller ones), instead of HiGHS.
- **Messages.** The warnings and errors have the texts of rclsp and pyclsp, with ASCII notation in the Step 2 reasons (`||A_k^+*(A_k*z - w*)||_2`, `A_k*z = w*`, `||V_k'*y||_2`) and with MATLAB terms in the input errors (`[]` for *None*/`NULL`, `[lo hi]` pairs). Errors have the identifier `mclspl2:input`, warnings `mclspl2:warn`.
- **Value semantics.** MATLAB structs are values: `clspl2_corr` and `clspl2_ttest` return the updated model as a second output.
- **Random numbers.** `clspl2_ttest` seeds the generator with `rng(seed)` (the stored seed, 123456789, or the given one) for every call and restores its state afterward, also after an error; the samples differ from those of pyclsp and rclsp. The sample is recomputed on every call (pyclsp and rclsp cache it by settings): with the same seed, a repeated call gives the same sample, and `'reset'` is accepted for API parity only.
- **Indexing and types.** Indices are 1-based (`C_idx`, `S_idx`, `constraint`); `[]` replaces *None*; `bounds` use `-Inf`/`Inf` for an unbounded side (`NaN` is an error), and `[]` means no bounds (rclsp rejects an empty `list()`). Text, complex and other non-numeric inputs are errors (`mclspl2:input`), also in refits and in the diagnostics; sparse matrices are used as dense ones.
- **GNU Octave.** Tested with GNU Octave 11.3. GNU Octave 7.3 is not supported: with its LAPACK rounding, the active set of Step 1 does not converge on a rank-deficient table with equal bounds, which MATLAB, Octave 11.3 and pyclsp solve exactly. Octave's `containers.Map` cannot hold long keys, so mclspl2 keeps its sets of visited active sets in cell arrays.

`tests/test_mclspl2.m` (137 tests, MATLAB and GNU Octave) checks the estimator against reference fits and a correlogram of pyclsp, the examples of the changes of rclsp 3.1.0 and pyclsp 5.1.0 at α = 1 (small values next to large ones, the polishes, connected blocks, exact zero rows, the range-safe norms and statistics, the right-tail p-value, the componentwise residual signs of `r` > 1), the certification cases of Stata's `clspl2` 2.1.0 and the regressions of the earlier release checks:

```matlab
addpath('path/to/mclspl2/tests'); test_mclspl2
```

**Parity with rclsp.** On 2694 problems at α = 1 (9 sets of general, AP (TM) and CMLS (RP) problems with bounds, signed slacks, scaling, `r` = 1 and 2, zero diagonals, Z masks, `rcond`, `tolerance` and tables with cells from 0 to 10¹⁵), mclspl2 agreed with rclsp 3.1.0 (z within 10⁻⁶ relative to max(1, |z_j|), the same `step1`, `final`, `polish` and `rank`) in 2559 fits in MATLAB R2026b and R2025b (identical results) and in 2595 in GNU Octave 11.3; for comparison, pyclsp 5.1.0 agreed with rclsp in 2672, Stata's `clspl2` 2.1.0 in 2556 and CLSPModels.jl 1.0.0 in 2693. Every difference falls into one of these classes:

| Class | MATLAB | Octave | What differs |
|---|---|---|---|
| `r` > 1 residual signs | 83 | 52 | residual signs of `Q` taken from residuals of at most 16·eps·max\|`b`\| that one implementation computes as exactly 0 and the other as rounding noise; x changes by up to its own order (see *r > 1 and rounding* in [Limitations](#limitations)) |
| Rounding and solver tolerance | 43 | 37 | z within 10⁵·eps·max(\|`b`\|, \|z\|) (all but one within 50·eps·max(\|`b`\|, \|z\|)): the rounding of small cells next to large ones and the tolerance (10⁻¹⁰) of OSQP in rclsp, which the exact dual Newton solution does not have |
| Status only (z equal) | 8 | 8 | rclsp's CVXR solver failed or was *'optimal_inaccurate'* where mclspl2 is *'optimal'* (5 and 6), its polish flag (2 and 1) or a singular value at the cutoff (`rank`, 1) |
| Ill-conditioned | 1 | 1 | σ_min/σ_max ≈ 3·10⁻¹² with z ≈ 4·10¹⁰: rclsp, pyclsp and CLSPModels.jl disagree with each other as well; mclspl2 and Stata's `clspl2` agree with each other at a lower objective (see *Solver paths with nearly dependent columns* in [Limitations](#limitations)) |
| Non-unique zhat | 0 | 1 | two equal columns with `'final', false`: zhat (a non-unique bounded least-squares minimizer, see *Which minimizer*) takes the other column, with the same fit |

## What's New in 1.1.4

Version 1.1.4 has a new cover image, which is now stored in the repository (`resources/mclspl2.png`, with a small copy for GNU Octave in `doc/mclspl2.png`); the code and the results are unchanged. The notes of versions 1.1.2, 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.2 republishes version 1.1.1 with the File Exchange metadata in the `.mltbx`: tags and a cover image; the code and the results are unchanged. The notes of versions 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.1 adds the MATLAB package definition `resources/mpackage.json` (version, identifier, release compatibility) for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`), a File Exchange badge and the installation from File Exchange, the GitHub release, conda and GNU Octave's `pkg`; the code and the results are unchanged. The notes of versions 1.1.0 and 1.0.0 follow.

Version 1.1.0 republishes version 1.0.0 (2026-12-06) under a new number for MATLAB Central File Exchange, which does not accept a version twice; the code and the results are unchanged, and the version references in the documentation are updated. The notes of version 1.0.0 follow.

Version 1.0.0 is the first release: the MATLAB implementation of the methodology of pyclsp 5.1.0 and rclsp 3.1.0 at α = 1, without toolboxes, after Stata's `clspl2` 2.1.0 (this amended release replaces the earlier 1.0.0 and 1.0.1, which followed pyclsp 5.0.0 and 5.0.1); the full list is in [CHANGELOG.md](CHANGELOG.md).

- `clspl2` and `clspl2_solve`: the two-step CLSP estimator with the canonical form `A` = [`C` | `S`; `M` | `Q`] (AP (TM), CMLS (RP) and general problems), the iterated (`'r'` > 1), bounded (`'bounds'`, `'slack_sign'`) and scaled (`'scale'`) first step on `A`_k and the verified second step at α = 1.
- **Componentwise tolerances.** Every tolerance of a row or a variable is relative to its own terms, with an absolute floor equal to the rounding error of the quantity computed: the bounded first step releases and checks every variable in the terms of its own rows, Step 2 checks every row of its result in its own terms, and the residual signs of `r` > 1 are taken in the terms of each row, so that small values next to large ones are estimated and checked in their own scale ([Step 1](#bounds-and-signed-slacks-bounded-variable-least-squares), [Solver and Verification](#solver-and-verification)).
- **Step 2.** The exact dual semismooth Newton method, solved in the correction from zhat with exact and relaxed bounds, the variables held at a bound by their rows set to it, the polish on the active set that releases the variables an unmet row needs, and the exact polish (a primal active-set method with its own small linear programs).
- **Connected blocks, zero rows, refinement.** Blocks of `A` with no unknown in common are solved apart when their scales differ by more than 10⁶, a warning reports a connected block whose rows differ in scale by more than 10¹², exact zero rows are left out of `A`_k, and the least-squares solves of Step 1 are refined once in the rows ([Connected Blocks](#connected-blocks-and-row-scales)).
- **Range-safe numbers.** ρ, `residual`, `eq_error`, the NRMSE, R², the sensitivity bands, the column lengths of `'scale'` and the norms of the diagnostics are computed without overflow or underflow; an exactly constant `b` has sd = 0.
- `clspl2_corr`, `clspl2_ttest` (the right tail computed directly) and `clspl2_summary`; the refits of the diagnostics keep the settings of the fit, `cond_tolerance` included.
- Input validation with `mclspl2:input`, with the messages of rclsp; help texts with the topics of rclsp's manual pages; test suite `tests/test_mclspl2.m` (137 tests, MATLAB and GNU Octave).

## Citing

If you use CLSP in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

mclspl2, version 1.1.4: A Modular Two-Step Convex Optimization Estimator for Ill-Posed Problems [MATLAB package]. [https://github.com/econcz/mclspl2](https://github.com/econcz/mclspl2)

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
  note    = {MATLAB package version 1.1.4},
  url     = {https://github.com/econcz/mclspl2}
}
```

## Acknowledgments

The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
