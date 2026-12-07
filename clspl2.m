function model = clspl2(varargin)
%CLSPL2 Convex Least Squares Programming (CLSP) estimator at alpha = 1.
%
%   Syntax:
%
%     model = clspl2('problem', '', 'C', [], 'S', [], 'M', [], 'b', B, ...
%                    'm', [], 'p', [], 'i', 1, 'j', 1, ...
%                    'zero_diagonal', false, 'r', 1, 'Z', [], ...
%                    'rcond', [], 'tolerance', [], 'iteration_limit', [], ...
%                    'final', [], 'alpha', [], 'cond_tolerance', [], ...
%                    'bounds', [], 'slack_sign', [], 'scale', [])
%     model = clspl2_solve(model, 'Name', Value, ...)
%
%   Description:
%
%   clspl2 estimates an underdetermined, ill-posed or structurally
%   constrained least-squares problem by Convex Least Squares Programming
%   (CLSP) and returns the fitted model as a struct; clspl2_solve refits an
%   existing model. CLSP is a two-step estimator: (1) a pseudoinverse
%   estimate (Moore-Penrose, or Bott-Duffin with a projector Z), optionally
%   iterated for refinement and, with 'bounds' or 'slack_sign', computed by
%   bounded-variable least squares; (2) a convex correction (Ridge, alpha =
%   1) that keeps the fit of Step 1 and selects, among the equally
%   well-fitting solutions, the one closest to the unbounded estimate. It
%   implements the methodology of rclsp 3.1.0 and pyclsp 5.1.0 at alpha = 1
%   and solves Step 2 exactly by a dual semismooth Newton method, without
%   toolboxes (also in GNU Octave 11). The options are name-value pairs and
%   correspond by name to the arguments of clsp() in rclsp and of
%   CLSP().solve() in pyclsp; [] keeps the default (in clspl2_solve, the
%   stored value, except for r and cond_tolerance).
%
%   Options:
%
%     'problem' : char, default = ''
%       Structural template for the construction of A, matched by a
%       substring of the lower-cased string: 'ap' or 'tm' (allocation or
%       tabular matrix problem, AP (TM): X in R^{m x p} stored row by row,
%       C built from m, p, i and j, a supplied C with m*p columns appended
%       below the row and column sums), 'cmls' or 'rp' (constrained-model
%       least squares, regression problem: both C and M required) or
%       anything else (general problem with C and/or M).
%
%     'C', 'S', 'M' : numeric matrix or []
%       Blocks of A = [C S 0; M 0 Q]: constraint rows C (e.g. known totals
%       or linear restrictions), the coefficients S of their slacks (S_ii =
%       +1 for a "<=" row, -1 for a ">=" row) and model rows M (e.g.
%       observations or known cells). A missing block is a zero block of
%       conformable size; a scalar is read as a 1 x 1 matrix. Logical and
%       sparse inputs are used as dense doubles.
%
%     'b' : numeric vector
%       Right-hand side, one entry per row of A: b_C, then b_M (for AP: the
%       row sums, the column sums, the rows of a supplied C and the rows of
%       M; the zeros of zero_diagonal are appended automatically). Required
%       for a new specification; in a refit, a new b replaces the stored
%       one.
%
%     'm', 'p' : integer or []
%       Dimensions of X in R^{m x p}, required for AP; x is the row-major
%       vectorization of X and is returned as an m x p matrix. In other
%       problems, they only set the shape of x: m*p (or m or p alone, a
%       divisor) must match the number of columns of C and M. Both must be
%       positive whole numbers.
%
%     'i', 'j' : integer, default = 1
%       Grouping sizes of the row and column sums in AP: each row-sum row
%       covers i consecutive rows of X, each column-sum row j consecutive
%       columns; m and p must be divisible by i and j.
%
%     'zero_diagonal' : logical, default = false
%       If true, adds the model rows x_kk = 0 for the diagonal of X in AP.
%       They are least-squares rows, appended to M and b_M; no row is
%       merged or removed. For an exact zero, use bounds with lo = hi = 0.
%
%     'r' : integer, default = 1
%       Number of refinement iterations of Step 1 (>= 1; used only with M
%       rows). For r > 1, Q = diag(-sign(e_M)), e_M = b_M - M*x, whose
%       entries with |e_i| <= tolerance*(|b_M| + |M|*|x|)_i, within the
%       terms of their own row, count as exact zeros. The iteration stops
%       when the NRMSE changes by less than tolerance (or is Inf twice),
%       after r iterations or once the iterations exceed iteration_limit.
%       Without 'scale', Q has entries +-1 in any units, so a common
%       rescaling of C, S, M and b can change the estimate for r > 1.
%
%     'Z' : numeric matrix or []
%       Symmetric idempotent matrix (projector) of size (n + s) x (n + s)
%       that defines the subspace of the Bott-Duffin inverse ([]: the
%       identity, Moore-Penrose); checked within tolerance (absolute).
%       zhat0, zhat and z lie in the range of Z. With bounds, slack_sign
%       or scale, Z must be diagonal (0/1).
%
%     'rcond' : numeric, logical or [], default = [] (false)
%       Relative cutoff on the singular values of A*Z that defines A_k,
%       used in Step 1, for w* and rho and in Step 2: false: sqrt(max(m,
%       n)*eps), m the rows of A*Z that are not exactly zero; true:
%       tolerance; a number: the given cutoff, finite and in [0, 1).
%
%     'tolerance' : numeric or [], default = [] (sqrt(eps))
%       Convergence tolerance of r > 1 and the relative tolerance of every
%       componentwise check: the residual signs of r > 1, the bound and KKT
%       tolerances of the bounded Step 1 (in the terms of each variable's
%       rows), the feasible anchor, the rows and bounds of Step 2
%       (sqrt(tolerance) of each row's terms and each variable's size), its
%       polishes and the error in the units of z, tol_v =
%       sqrt(tolerance)*s_u; also the tolerance of the check of Z. A finite
%       positive number.
%
%     'iteration_limit' : integer or [], default = [] (50)
%       Limit of the refinement loop (r > 1) and of the passes of the
%       bounded Step 1, after which its active set is continued with
%       Bland's rule for at most 10*n further passes ('bvls fallback'). A
%       positive whole number; values above 2^31 - 1 are stored at that
%       limit, as in rclsp.
%
%     'final' : logical or [], default = [] (true)
%       If true, Step 2 is solved; otherwise z = zhat.
%
%     'alpha' : numeric or [], default = [] (1)
%       The weight of Step 2. mclspl2 solves Step 2 at alpha = 1 (Ridge)
%       only, so 'alpha' must be empty or 1. For the Lasso (alpha = 0) or
%       the Elastic Net, use mclsp (https://github.com/econcz/mclsp).
%
%     'cond_tolerance' : numeric or [], default = [] (1e-14)
%       Relative singular-value cutoff of the condition numbers, a finite
%       number in [0, 1); kept in the model and reused by the refits of
%       clspl2_corr and clspl2_ttest.
%
%     'bounds' : [], [lo hi] or an n x 2 matrix, default = []
%       Bounds on x, enforced in Step 1 by bounded-variable least squares on
%       A_k and imposed in Step 2: [] (none), [lo hi] (the same for all x)
%       or one pair per x variable (per column shared by C and M). +-Inf is
%       an unbounded side; [-Inf Inf] gives the same results as no bounds.
%       lo <= hi is required; NaN, lo = Inf, hi = -Inf and complex
%       endpoints are errors. They apply to x only (the slacks are
%       restricted by slack_sign), require a diagonal (0/1) Z and must
%       admit 0 on a coordinate excluded by Z.
%
%     'slack_sign' : logical or [], default = [] (false)
%       If true, the slacks of S must be >= 0 (S_ii = +1 encodes <=, -1
%       encodes >=), enforced like bounds. The constraint rows remain
%       least-squares rows: a row is free on its feasible side and fitted
%       in least squares on its infeasible side. The residual slacks of Q
%       are never constrained.
%
%     'scale' : logical or [], default = [] (false)
%       If true, the columns of A*Z are equilibrated: both steps are solved
%       for A*Z*D, D = diag(1/||(A*Z)_j||_2) (range-safe; 1 for zero
%       columns), in u = D^-1*z, and z = D*u is returned. rcond, rank and
%       sv_discarded then refer to A*Z*D, and the minimum-norm selection
%       is made in u. Requires a diagonal (0/1) Z.
%
%   In clspl2_solve, final, rcond, tolerance, iteration_limit, Z, bounds,
%   slack_sign and scale keep their stored values if not given, whereas r
%   and cond_tolerance return to their defaults (1 and 1e-14). Without 'C',
%   'M' and ('m', 'p'), the stored specification (A_base, i.e. A without Q)
%   is reused, with a new 'b' if given.
%
%   Details:
%
%   All rows are least-squares rows, the constraint rows C included: in an
%   inconsistent system, the fit of the C rows is traded off against the
%   fit of the M rows. Only bounds and the sign of the S slacks are
%   enforced exactly; a hard-constraint mode is not implemented. Every
%   tolerance of a row or a variable is componentwise, in its own terms,
%   with an absolute floor equal to the rounding error of the quantity
%   computed; norms and statistics are computed without overflow or
%   underflow.
%
%   Step 1. A_k is A*Z with the singular values <= rcond*sigma_max set to
%   zero (one SVD); it is used throughout. zhat0 = A_k^+*b, refined once in
%   the rows of A_k (the correction lies in the range of the pseudoinverse,
%   so that zhat0 stays the minimum-norm solution). Rows of A*Z that are
%   exactly zero are left out of A_k (an inconsistent one adds b_i^2 to
%   rho^2 and residual^2). With bounds or slack_sign, zhat solves min
%   ||b - A_k*z||_2 s.t. the bounds by bounded-variable least squares (the
%   Lawson-Hanson active-set method in the bounded form of Stark and
%   Parker), in the basis U_k of the range of A_k: a fixed variable is
%   released when its column-weighted KKT violation exceeds the rounding
%   level of its own gradient, f_j = (|A_k|'*e)_j / w_j (e_i: the rounding
%   level of row i), the result is verified with tol_j =
%   max(tolerance*(|A_k|'*(|A_k|*|z| + |b|))_j / w_j, f_j), the bound
%   tolerance is tolerance times the size of z_j in its smallest row, and
%   a clipped variable that changes a row by more than its rounding level
%   is fixed and the free set solved again. A failing cycle, the iteration
%   limit or a failed verification continue the active set with Bland's
%   rule ('bvls fallback'); if that fails, the last feasible point is kept.
%
%   Step 2 (final = true). w* = A_k*zhat, rho = ||b - w*||_2 and z =
%   argmin ||z - zhat0||_2^2 s.t. A_k*z = w* and the bounds. The clipped
%   anchor is returned without a solver ('none (anchor feasible)') if each
%   component and every row is met in its own terms; a system without rows
%   or columns returns it as 'none (no equality rows)'. Otherwise the
%   program is solved in the correction y = (u - u_hat)/s_d from the
%   bounded Step 1 fit by a dual semismooth Newton method ('dual Newton
%   (MATLAB)'), twice: with the exact bounds and with bounds relaxed by
%   1e-10 times each variable's size (the tolerance of OSQP in rclsp and
%   pyclsp; kept only if its objective is lower). The variables that a row
%   holds at a bound are set to it. The solution is verified (each bound
%   within sqrt(tolerance) of the variable's size, every row within
%   sqrt(tolerance) of its terms plus its floor, ||A_k^+*(A_k*z - w*)||_2
%   <= tol_v, the objective not above that of zhat), polished on its
%   active set (releasing the variables that an unmet row needs) and, with
%   a diagonal Z, polished to the exact minimizer (a primal active-set
%   method; status.polish true). On failure, z = zhat with a warning.
%
%   Connected blocks. With r = 1 (or without M rows) and a diagonal Z, the
%   connected blocks of A*Z (rows joined by its exact nonzeros) are solved
%   apart, each at its own scales with the singular-value cutoff of the
%   whole model, when their scales differ by more than 1e6. Within a
%   block, rows are met in their own terms only while their scales differ
%   by at most 1e12 (else a warning).
%
%   See How CLSP Works in the README for the formulas and examples.
%
%   Returns (the model struct; the fields have the names of the attributes
%   of the pyclsp class):
%
%     A, A_base - design matrix [C S 0; M 0 Q] (Q empty for r = 1, else
%       diag(-sign(e_M))) and the same without Q, from which refits start
%     spec - the fit specification (problem, C, S, M, m, p, i, j,
%       zero_diagonal)
%     C_idx, S_idx - [rows columns] of C, and the column range [first
%       last] of S in A (no S if last < first)
%     b, Z - right-hand side and projector
%     rcond, tolerance, cond_tolerance, iteration_limit, final, alpha,
%       bounds, slack_sign, scale - settings of the fit
%     x_lb, x_ub - normalized bounds on x (-Inf/Inf if unbounded)
%     zhat0, zhat - unbounded Step 1 estimate (the anchor of Step 2) and
%       the (bounded) Step 1 estimate
%     r, r_max - refinement iterations performed and requested
%     rank, sv_discarded - effective rank of A*Z (A*Z*D with scale) and
%       the discarded singular values, padded with zeros to min(m, n) -
%       rank values (empty if none; of a split model, over the blocks)
%     fixed, fixed_at - final working set of the bounded Step 1 (logical
%       over z) and the pass at which each was fixed (0 = free); not the
%       set of binding bounds
%     z, x, y - final solution, its variable part (m x p or a column) and
%       its slack part (the S slacks, then the residual slacks of Q)
%     rho - ||b - w*||_2 on the retained system, with the zero rows (NaN if
%       final is false); residual - ||b - A*z||_2 with the original A
%     status - struct with the fields
%       step1 - 'converged', 'bvls fallback' or 'not converged: <reason>'
%       rho - 'pinv', 'bvls' or 'skipped'
%       final - 'optimal', 'optimal_inaccurate' (a dual Newton exit at
%         ||F|| <= 1e-6 that passed the verification), 'fallback:
%         <reason>' or 'skipped'
%       solver - 'dual Newton (MATLAB)', 'none (anchor feasible)', 'none
%         (no equality rows)' ('' if skipped)
%       retry - reasons of retries, '; '-separated (always '' here)
%       polish - true if a polished point passed the checks of every row
%         in its own terms, else false ([] if skipped)
%       tol_v - sqrt(tolerance)*s_u (NaN if skipped)
%       kkt_error - largest KKT violation of zhat on A_k
%       bound_error, eq_error - largest bound violation of z and
%         ||A_k*z - w*||_2 (NaN if skipped)
%       scale - whether the columns were scaled
%     kappaC, kappaB, kappaA - condition numbers of C_canon = [C S 0], of
%       A*C_canon^+ and of A (cutoff cond_tolerance; not rcond)
%     nrmse, nrmse_partial, r2_partial - NRMSE of A and NRMSE and R^2 of
%       the M rows (Inf/NaN for sd(b) = 0; NaN without M rows)
%     z_lower, z_upper, x_lower, x_upper, y_lower, y_upper - heuristic
%       sensitivity bands z -/+ |z|*kappaA*||b - A*z||_2/||b||_2
%       (-Inf/Inf for b = 0)
%     seed - seed of clspl2_ttest (123456789)
%     rmsa, rmsa_i, ..., rmsa_failures, nrmse_ttest, nrmse_ttest_failures
%       - results of clspl2_corr and clspl2_ttest
%
%   A fit is usable as intended if status.step1 is 'converged' or 'bvls
%   fallback' and status.final does not start with 'fallback'.
%
%   Warnings and troubleshooting (identifier mclspl2:warn; the outcome is
%   recorded in model.status; warning('off', 'mclspl2:warn') silences
%   them):
%
%     'Bounded least-squares active set did not converge (<reason>); the
%     active set was continued with Bland's rule (N passes)' - the bounded
%     Step 1 cycled at a point that failed the KKT verification, reached
%     iteration_limit passes or failed the verification, and its
%     continuation converged and passed the verification ('bvls
%     fallback'). Usually nothing to do; else try 'scale', true or a larger
%     iteration_limit.
%     'Bounded least-squares active set did not converge (<reason>[;
%     continued with Bland's rule: no verified point]); the last feasible
%     estimate is kept' - zhat is feasible but not a verified minimizer.
%     Equilibrate the columns ('scale', true) or discard near-null
%     directions with a larger 'rcond'.
%     'the rows of a connected block of A differ in scale by a factor of
%     ... (> 1e+12): its small rows are met only to the rounding of its
%     large ones, and their fit may be inaccurate' - check the small rows
%     (model.b - model.A*model.z); measure the quantities in closer units
%     or model them as separate blocks.
%     'Step 2 failed (<reason>); falling back to zhat' - the dual Newton
%     method did not converge or its solution failed the verification (a
%     bound crossed, ||A_k^+*(A_k*z - w*)||_2 > tol_v, a row of A_k*z = w*
%     unmet in its own terms, the objective above that of zhat). zhat
%     remains a (bounded) least-squares solution; try 'scale', true or a
%     larger 'rcond'.
%   With sd(b) = 0, no warning is issued: NRMSE is Inf and R^2 NaN.
%
%   Errors (identifier mclspl2:input; the messages of rclsp's clspError
%   in MATLAB terms):
%
%     Right-hand side vector b must be provided. / At least one of C, M,
%     m, or p must be provided. / At least one of C or M must be provided.
%     Both m and p must be specified. / m = ... must be divisible by i =
%     .... / m must be a positive whole number. (likewise p, i, j)
%     C must have ... columns. / Both C and M must be provided.
%     C and S must have the same number of rows: .... / C and M must have
%     the same number of columns: .... / m = ... and p = ... do not match
%     the ... columns of C and M (x is m x p).
%     The matrix A and vector b must have the same number of rows: ....
%     b must have ... rows (C and M; the ... zero-diagonal rows are
%     appended), got ....
%     C must be a real numeric matrix. / C must have at most 2 dimensions.
%     (likewise S, M, Z) / b must be a real numeric vector. / b must have
%     at most 1 dimension, got 2. / problem must be a string.
%     C, S, M, Q and b must be finite (no NaN or inf). / C, S, M, b and Z
%     must be finite (no NaN or inf).
%     Number of refinement iterations r must be >= 1. / iteration_limit
%     must be a positive whole number.
%     Matrix Z must be symmetric, idempotent and match the number of
%     columns in A: ....
%     bounds must be empty, a [lo hi] pair, or an ... x 2 (or 1 x 2)
%     matrix of [lo hi] pairs with lo <= hi. / bounds must be real, not
%     complex. / bounds require a diagonal (0/1) Z. / scale requires a
%     diagonal (0/1) Z. / bounds conflict with Z: a coordinate excluded by
%     Z (Z_jj = 0) is 0, but its bounds exclude 0.
%     mclspl2 solves Step 2 at alpha = 1 (Ridge); alpha must be empty or 1.
%     cond_tolerance must be empty or a finite number in [0, 1). / rcond
%     must be empty, true, false or a finite number in [0, 1). / tolerance
%     must be a finite positive number. / final must be empty, true or
%     false. (likewise slack_sign, scale, zero_diagonal)
%     Pseudoinverse estimate zhat failed: SVD did not converge. /
%     Pseudoinverse estimate zhat failed.
%     clsp: options must be name-value pairs. / clsp: unknown option '...'.
%     / clsp: option names must be strings.
%   Catch them with try ... catch err, if ~strcmp(err.identifier,
%   'mclspl2:input'), rethrow(err); end, ... end.
%
%   Limitations:
%
%   - The rows of C are soft (least-squares) rows; signed slacks are not
%     hard inequalities. Without active bounds or slack_sign and with a
%     diagonal Z, Step 2 returns zhat.
%   - All steps use A_k: a discarded singular value is an exact zero, and
%     the default cutoff grows with the number of rows.
%   - Within a connected block, rows are met in their own terms only while
%     their scales differ by at most 1e12; a variable whose own rows differ
%     in scale by more than about 1e5 can stop short in Step 1.
%   - Ill-conditioning is reported (kappaA, the bands), not removed.
%   - zhat is unique only if the free columns have full column rank; the
%     minimum-norm solution is that of Step 2 with Z = I.
%   - For r > 1, the signs of Q can be taken from rounding-level
%     residuals, so x can differ between platforms and implementations by
%     up to its own order; without 'scale', r > 1 also depends on the
%     units.
%   - With nearly dependent free columns, the exact Step 2 minimizer and
%     the points of rclsp and pyclsp within their solver tolerance can
%     differ.
%   - Dense linear algebra: time and memory grow quickly with the number
%     of unknowns.
%   See Limitations and MATLAB-Specific Differences in the README.
%
%   References:
%
%   Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
%   Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
%   Mathematics, 13(21), 3476. https://doi.org/10.3390/math13213476
%   Lawson, C. L., and Hanson, R. J. (1974). Solving Least Squares
%   Problems. Prentice-Hall.
%   Stark, P. B., and Parker, R. L. (1995). Bounded-Variable Least-Squares:
%   An Algorithm and Applications. Computational Statistics, 10, 129-141.
%
%   Examples:
%
%     % AP (TM) 3 x 3 with known row and column sums and x >= 0
%     model = clspl2('problem', 'ap', 'm', 3, 'p', 3, ...
%                    'b', [6 5 6 3 6 8], 'bounds', [0 Inf]);
%     model.x
%     model.status
%
%     % CMLS (RP) with a soft restriction beta_1 + beta_2 = 1
%     rng(1); D = [ones(50, 1), randn(50, 1)];
%     y = D * [0.8; 0.6] + 0.1 * randn(50, 1);
%     model = clspl2('problem', 'cmls', 'C', [1 1], 'M', D, 'b', [1; y]);
%     model.x'
%
%     % a small cell next to a large one, in its own terms
%     model = clspl2('C', eye(2), 'b', [1 1e15], 'bounds', [0 2; -Inf Inf]);
%     model.x'
%
%   See also CLSPL2_SOLVE, CLSPL2_CORR, CLSPL2_TTEST, CLSPL2_SUMMARY.
model = solve_core_(model_(), opts_(defaults_(), varargin, 'clsp'));
end

function d = defaults_()
d = struct('problem', '', 'C', [], 'S', [], 'M', [], 'b', {{}}, ...
           'm', [], 'p', [], 'i', 1, 'j', 1, 'zero_diagonal', false, ...
           'r', 1, 'Z', [], 'rcond', [], 'tolerance', [], ...
           'iteration_limit', [], 'final', [], 'alpha', [], ...
           'cond_tolerance', [], 'bounds', [], 'slack_sign', [], ...
           'scale', []);
end
