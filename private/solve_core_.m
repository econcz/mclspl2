function model = solve_core_(model, o, ctx)
% SOLVE_CORE_ The two steps of CLSP at alpha = 1 (see clspl2.m); `o` is the
% struct of options. `ctx` (optional) marks the solve of one connected block
% of a split model: ctx.cut is the absolute singular-value cutoff of the
% whole model; the block is not split again and returns before the
% condition numbers and statistics (see solve_blocks_).
%   Step 1: zhat0 = A_k^+*b from one SVD of A*Z (A*Z*D with 'scale'),
%   refined once in the rows of A_k; with bounds or signed slacks, zhat is
%   the bounded least-squares solution on A_k (bvls_), each variable judged
%   in the terms of its own rows; r > 1 rebuilds Q from the residual signs.
%   Step 2: min ||u - u0||^2 s.t. A_k*u = w* and the bounds, in the
%   correction y = (u - u_hat)/s_d, by a dual semismooth Newton method
%   (step2_), polished on its active set (polish_) and, with a diagonal Z,
%   to the exact minimizer (polish_en_); every row and bound is verified in
%   its own terms (p2_).
if nargin < 3, ctx = struct('cut', []); end
sub = ~isempty(ctx.cut);
H = @helpers_;
% (rmsa), (nrmse_ttest) Reset previous diagnostics
for f = {'rmsa', 'rmsa_i', 'rmsa_dkappaC', 'rmsa_dkappaB', 'rmsa_dkappaA', ...
         'rmsa_dnrmse', 'rmsa_dzhat', 'rmsa_dz', 'rmsa_dx', 'nrmse_ttest'}
    model.(f{1}) = [];
end
model.rmsa_failures = 0;
model.nrmse_ttest_failures = 0;

% (controls) Scalar options, validated before any use
flags = {'final', 'slack_sign', 'scale', 'zero_diagonal'};
for k = 1:numel(flags)
    v = o.(flags{k});
    if ~(isempty(v) || (isscalar(v) && (islogical(v) || ...
            (isnumeric(v) && isreal(v) && (v == 0 || v == 1)))))
        error('mclspl2:input', '%s must be empty, true or false.', flags{k});
    end
end
if ~isempty(o.alpha) && ~(isnumeric(o.alpha) && isscalar(o.alpha) && ...
        isreal(o.alpha) && o.alpha == 1)
    error('mclspl2:input', ['mclspl2 solves Step 2 at alpha = 1 (Ridge); ' ...
          'alpha must be empty or 1.']);
end
if ~isempty(o.cond_tolerance) && ~(isnumeric(o.cond_tolerance) && ...
        isscalar(o.cond_tolerance) && isreal(o.cond_tolerance) && ...
        isfinite(o.cond_tolerance) && ...
        o.cond_tolerance >= 0 && o.cond_tolerance < 1)
    error('mclspl2:input', ['cond_tolerance must be empty or a finite ' ...
          'number in [0, 1).']);
end
% kept for the refits of corr and ttest ([]: the internal cutoff)
model.cond_tolerance = double(o.cond_tolerance);

% (A), (b) Construct a conformable canonical form for the CLSP estimator
zd = ~isempty(o.zero_diagonal) && logical(o.zero_diagonal);
if ~isempty(o.C) || ~isempty(o.M) || (~isempty(o.m) && ~isempty(o.p)) || ...
        (isnumeric(o.C) && size(o.C, 2) > 0) || ...
        (isnumeric(o.M) && size(o.M, 2) > 0)
    model = canonize_(model, o.problem, o.C, o.S, o.M, o.b, o.m, o.p, ...
                      o.i, o.j, zd);
elseif isequal(size(model.A_base), [0 0])
    error('mclspl2:input', 'At least one of C, M, m, or p must be provided.');
elseif ~isempty(o.b)                                   % stored A, new b
    if ~((isnumeric(o.b) || islogical(o.b)) && isreal(o.b) && ...
            min(size(o.b)) <= 1)
        error('mclspl2:input', 'b must be a real numeric vector.');
    end
    b = full(double(o.b(:)));
    if size(model.A_base, 1) ~= numel(b)
        error('mclspl2:input', ['The matrix A and vector b must have the ' ...
              'same number of rows: A has %d, but b has %d.'], ...
              size(model.A_base, 1), numel(b));
    end
    model.b = b;
end
model.A = model.A_base;                                % A without Q
k = model.C_idx(1); n_x = model.C_idx(2);

% (r), (Z), (rcond), (tolerance), (iteration_limit) Settings of Step 1
r = o.r;
if ~(isnumeric(r) && isscalar(r) && isreal(r) && isfinite(r) && r >= 1 && ...
        r == round(r))
    error('mclspl2:input', 'Number of refinement iterations r must be >= 1.');
end
n_col = size(model.A, 2);
if ~isempty(o.Z)
    if ~((isnumeric(o.Z) || islogical(o.Z)) && isreal(o.Z) && ismatrix(o.Z))
        error('mclspl2:input', 'Z must be a real numeric matrix.');
    end
    model.Z = full(double(o.Z));
elseif isempty(model.Z)
    model.Z = eye(n_col);
else
    model.Z = model.Z(1:min(n_col, end), 1:min(n_col, end));
end
if ~(all(isfinite(model.A(:))) && all(isfinite(model.b)) && ...
        all(isfinite(model.Z(:))))
    error('mclspl2:input', 'C, S, M, b and Z must be finite (no NaN or inf).');
end
if ~isempty(o.rcond)
    v = o.rcond;
    if ~(isscalar(v) && (islogical(v) || (isnumeric(v) && isreal(v) && ...
            isfinite(v) && v >= 0 && v < 1)))
        error('mclspl2:input', ['rcond must be empty, true, false or a ' ...
              'finite number in [0, 1).']);
    end
    model.rcond = v;
end
if ~isempty(o.tolerance)
    v = o.tolerance;
    if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v > 0)
        error('mclspl2:input', 'tolerance must be a finite positive number.');
    end
    model.tolerance = double(v);
end
if ~isempty(o.iteration_limit)
    v = o.iteration_limit;
    if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && ...
            v >= 1 && v == round(v))
        error('mclspl2:input', ['iteration_limit must be a positive whole ' ...
              'number.']);
    end
    model.iteration_limit = min(double(v), 2^31 - 1);
end
if ~isempty(o.bounds),     model.bounds     = o.bounds; end
if ~isempty(o.slack_sign), model.slack_sign = logical(o.slack_sign); end
if ~isempty(o.scale),      model.scale      = logical(o.scale); end
tol = model.tolerance;
Z = model.Z;
if size(Z, 1) ~= size(Z, 2) || size(Z, 1) ~= n_col
    error('mclspl2:input', ['Matrix Z must be symmetric, idempotent and ' ...
          'match the number of columns in A: expected (%d, %d), got ' ...
          '(%d, %d).'], n_col, n_col, size(Z, 1), size(Z, 2));
end
% an absolute test within tolerance (the entries of a projector are at
% most 1 in absolute value): a relative term of 1e-5 would accept e.g.
% Z = 0.999995 for tolerance 1e-12
if any(abs(Z(:) - reshape(Z.', [], 1)) > tol) || ...
        any(reshape(abs(Z * Z - Z), [], 1) > tol)
    error('mclspl2:input', ['Matrix Z must be symmetric, idempotent and ' ...
          'match the number of columns in A: Z is (%d, %d) but not ' ...
          'symmetric and idempotent (within tolerance).'], n_col, n_col);
end
% (x_lb), (x_ub) Bounds on x and, if signed, on the S-block slacks
[model.x_lb, model.x_ub] = bounds_(model.bounds, n_x);
S_idx = model.S_idx;
lb_z = -Inf(n_col, 1); ub_z = Inf(n_col, 1);
lb_z(1:n_x) = model.x_lb; ub_z(1:n_x) = model.x_ub;
if model.slack_sign && S_idx(2) >= S_idx(1)
    lb_z(S_idx(1):S_idx(2)) = 0;
end
bounded = any(isfinite(lb_z)) || any(isfinite(ub_z));
Z_diag = H('isdiag', Z, tol);
if bounded && ~Z_diag
    error('mclspl2:input', 'bounds require a diagonal (0/1) Z.');
end
if bounded && any((diag(Z) < 0.5) & ((lb_z > 0) | (ub_z < 0)))
    error('mclspl2:input', ['bounds conflict with Z: a coordinate excluded ' ...
          'by Z (Z_jj = 0) is 0, but its bounds exclude 0.']);
end
if model.scale && ~Z_diag
    error('mclspl2:input', 'scale requires a diagonal (0/1) Z.');
end

% (zhat) Bounded least squares on A_k, iterated if r > 1
model.r_max = r;
if size(model.A, 1) > k, r_mx = r; else, r_mx = 1; end
if ~isempty(o.final), model.final = logical(o.final); end
model.alpha = 1;                                       % Ridge (l2)
% (blocks) the connected blocks of A*Z (its exact nonzeros), if their
% scales differ by more than 1e6, are solved apart, Step 1 and Step 2 each
% at the scales of its own rows and unknowns (r = 1, a diagonal Z), with
% the cutoff rcond*sigma_max of the whole A*Z*D (of its rows that are not
% exactly zero): in one solve, the rounding of a block of 1e15 reached the
% rows of a block of 1 (x = 0 for x = 1 in x = 1, y = 1e15, 0 <= x <= 2)
if ~sub && r_mx == 1
    [n_blk, br, bc] = blocks_(model.A, model.Z, model.b, lb_z, ub_z);
    if n_blk
        AZ = model.A * model.Z;
        AZd = AZ .* dcol_(AZ, model.scale).';
        AZd = AZd(any(AZd ~= 0, 2), :);
        cut = rtol_(model, AZd) * max([svd_vals_(AZd); 0]);
        model = solve_blocks_(model, n_blk, br, bc, lb_z, ub_z, cut);
        model = finish_(model);
        return;
    end
end
nrmse_prev = NaN;
for n_iter = 1:r_mx
    if n_iter > 1                                      % construct Q and Z
        nrmse_prev = H('nrmse', model.b - model.A * model.zhat, model.b);
        rows = (k + 1):size(model.A, 1);
        M_x = model.A(rows, 1:n_x);
        x_hat = model.zhat(1:n_x);
        b_M = model.b(rows);
        e = b_M - M_x * x_hat;                         % e_M = b_M - M*x
        % rounding noise, relative to the terms of each row of b_M - M*x
        % (1.0.1: of max(||b||_2, ||M*x||_2), which zeroed the misfit of a
        % small row next to large ones)
        e(abs(e) <= tol * (abs(b_M) + abs(M_x) * abs(x_hat))) = 0;
        Q = diag(-sign(e));
        model.A = [model.A_base(:, 1:S_idx(2)), [zeros(k, size(Q, 2)); Q]];
        Z_delta = size(model.A, 2) - size(model.Z, 1);
        if Z_delta > 0                                 % augment Z by I
            model.Z = blkdiag(model.Z, eye(Z_delta));
            lb_z = [lb_z; -Inf(Z_delta, 1)];           %#ok<AGROW>
            ub_z = [ub_z;  Inf(Z_delta, 1)];           %#ok<AGROW>
        end
    end
    % (optional) column scaling D = diag(d), u = D^-1 * z, range-safe
    AZ = model.A * model.Z;
    d = dcol_(AZ, model.scale);
    lb_u = lb_z ./ d; ub_u = ub_z ./ d;
    % the exact zero rows of A*Z*D are left out of A_k (rin: the rows
    % kept): one with b_i = 0 changes nothing, one with b_i ~= 0 only adds
    % b_i^2 to rho^2 (and residual^2), and either made the rows of A_k
    % dependent
    AZd = AZ .* d.';
    rin = any(AZd ~= 0, 2);
    A_r = AZd(rin, :);
    b_r = model.b(rin);
    % A_k: A*Z*D with the singular values below the cutoff set to zero
    if isempty(A_r)
        U = zeros(size(A_r, 1), 0); sv = zeros(0, 1);
        V = zeros(size(A_r, 2), 0);
    else
        [U, Sg, V] = svd(A_r, 'econ');
        sv = diag(Sg);
        if any(~isfinite(sv))
            error('mclspl2:input', ['Pseudoinverse estimate zhat failed: ' ...
                  'SVD did not converge.']);
        end
    end
    % the cutoff rcond*sigma_max, the default rcond counting the rows kept,
    % or that of the whole model (a block)
    if sub, cut = ctx.cut; else, cut = rtol_(model, A_r) * max([sv; 0]); end
    keep = sv > cut;
    U_k = U(:, keep); V_k = V(:, keep);
    s_k = reshape(sv(keep), [], 1);                    % 0 x 1 if rank 0
    if all(keep), A_k = A_r; else, A_k = (U_k .* s_k.') * V_k.'; end
    model.rank = sum(keep);
    % (with the zero singular values of the zero rows, min(m, n) values)
    model.sv_discarded = [sv(~keep); zeros(min(size(AZd)) - numel(sv), 1)];
    % the minimum-norm least-squares estimate, refined once in the rows of
    % A_k: an SVD mixes them, so that rows of 23 next to one of 8.2e15 were
    % met only to eps*8.2e15; the correction lies in the row space, so that
    % u0 stays minimum-norm
    u0 = H('in_Z', model.Z, refine_(A_k, b_r, U_k.', s_k, V_k));
    model.zhat0 = d .* u0;
    % bounded least squares on A_k (BVLS), with the tolerances of each
    % variable in the terms of its own rows (1.0.1: tolerance*max|b| /
    % max|A*Z| and one KKT tolerance for all)
    if bounded
        if all(keep), noise = [];
        else, noise = (abs(U_k) .* s_k.') * abs(V_k).'; end
        [u_hat, fixed, fixed_at, s_step1, e_step1] = bvls_(A_k, b_r, ...
            lb_u, ub_u, diag(model.Z) > 0.5, tol, model.iteration_limit, ...
            U_k, noise);
    else
        u_hat = u0;
        fixed = false(size(model.A, 2), 1);
        fixed_at = zeros(size(model.A, 2), 1);
        s_step1 = 'converged';
        e_step1 = max([abs(A_k.' * (A_k * u_hat - b_r)); 0]);
    end
    model.zhat = min(max(H('in_Z', model.Z, d .* u_hat), lb_z), ub_z);
    model.nrmse = H('nrmse', model.b - model.A * model.zhat, model.b);
    % break on convergence (NRMSE Inf in both steps if sd(b) = 0)
    model.r = n_iter;
    if n_iter > 1 && (model.nrmse == nrmse_prev || ...
            abs(model.nrmse - nrmse_prev) < tol || ...
            n_iter > model.iteration_limit)
        break;
    end
end
model.fixed = fixed;
model.fixed_at = fixed_at;
if ~all(isfinite(model.zhat))
    model.zhat = NaN(size(model.A, 2), 1);
    error('mclspl2:input', 'Pseudoinverse estimate zhat failed.');
end
% (range) a connected block whose rows differ in scale by more than 1e12:
% its small rows are met only to the rounding of its large ones
warn_range_(A_r, u_hat, b_r);

% (z) Step 2 (if final), else z = zhat
st = struct('step1', s_step1, 'rho', 'skipped', 'final', 'skipped', ...
            'solver', '', 'retry', '', 'polish', [], 'tol_v', NaN, ...
            'kkt_error', e_step1, 'bound_error', NaN, 'eq_error', NaN, ...
            'scale', model.scale);
if model.final
    % (bounded) least-squares fitted vector (w) and its residual (rho),
    % also of the zero rows left out of A_k (b_i, with w*_i = 0)
    w = A_k * u_hat;                                   % A_k*u0 if unbounded
    if bounded, st.rho = 'bvls'; else, st.rho = 'pinv'; end
    model.rho = H('norm2', [b_r - w; model.b(~rin)]);
    [z_fin, s_fin, solver, pol, reason, tol_v] = step2_main_(A_k, U_k, ...
        V_k, s_k, keep, w, u0, u_hat, lb_u, ub_u, b_r, tol, model.Z);
    st.solver = solver;
    st.polish = pol;
    st.tol_v = tol_v;
    if isempty(reason)
        model.z = min(max(H('in_Z', model.Z, d .* z_fin), lb_z), ub_z);
        st.final = s_fin;
        model.nrmse = H('nrmse', model.b - model.A * model.z, model.b);
    else
        warning('mclspl2:warn', 'Step 2 failed (%s); falling back to zhat', ...
                reason);
        model.z = model.zhat;
        st.final = ['fallback: ' reason];
    end
    st.eq_error = H('norm2', A_k * (model.z ./ d) - w);
else
    model.z = model.zhat;
    model.rho = NaN;
end
model.residual = H('norm2', model.b - model.A * model.z);
st.bound_error = max([lb_z - model.z; model.z - ub_z; 0]);
model.status = st;
if sub, return; end                                    % (a block)
model = finish_(model);
end

function [z_fin, s_fin, solver, polished, reason, tol_v] = step2_main_( ...
    A_k, U_k, V_k, s_k, keep, w, u0, u_hat, lb_u, ub_u, b_r, tol, Z)
% Step 2 at alpha = 1 on the retained system: the anchor, else the dual
% Newton solution in the correction from u_hat, polished and verified
H = @helpers_;
reason = '';
% scale of the unknowns u: ||u_hat||_inf (else ||u0||_inf, else 1), of the
% normwise checks; the size of the correction s_d = min(||u_hat -
% u0||_inf, s_u), in which the program is solved (y = (u - u_hat)/s_d)
s_u = max([abs(u_hat); 0]);
if ~(s_u > 0 && isfinite(s_u)), s_u = max([abs(u0); 0]); end
if ~(s_u > 0 && isfinite(s_u)), s_u = 1; end
s_d = min(max([abs(u_hat - u0); 0]), s_u);
if ~(s_d > 0 && isfinite(s_d)), s_d = s_u; end
% objective of zhat, which is feasible: z must not be worse
d_u = min(max(u_hat, lb_u), ub_u) - u0;
f_hat = d_u.' * d_u;
f_tol = sqrt(tol) * max(f_hat, tol * (s_u + s_u^2));
% every tolerance of a row or an unknown below is componentwise: in the
% row's own terms or the unknown's own size, with a floor equal to the
% rounding error of the quantity computed (1.0.1: in the scale of the
% largest rows or unknowns, which hid a small row or unknown next to large
% ones); t_row, the terms of each row at u_hat, and sigma_j, the size of
% each unknown in its largest row, over the coefficients above sqrt(eps)
% of the largest of their column (0 in no row)
ep = eps;
eps_r = 30 * ep;
A_abs = abs(A_k);
t_row = A_abs * abs(u_hat) + abs(w);
sig = zeros(size(A_k, 2), 1);
if ~isempty(A_k)
    a_sg = A_abs > sqrt(ep) * max(A_abs, [], 1);
    sig = max((a_sg .* t_row) ./ (A_abs + ~a_sg), [], 1).';
end
% the retained system and the floor of each row (p2_): the rounding of its
% unknowns, 10*eps*(|A_k|*sigma)_i, and the noise of a truncated A_k,
% 30*eps*(|U_k|*S_k*|V_k|'*|u|)_i
P = struct('A', A_k, 'Aa', A_abs, 'U', U_k, 'w', w, ...
           'fl_rnd', 10 * ep * (A_abs * sig), 'trunc', any(~keep), ...
           'Ua', abs(U_k), 'sk', s_k, 'Va', abs(V_k));
% the normwise checks, which can only reject a point: tol_v of the error
% in the units of u, ||A_k^+*(A_k*u - w*)||_2, reported in tol_v; tol_a,
% the same for the anchor
tol_v = sqrt(tol) * s_u;
tol_a = tol * s_u;
% variables held at a bound by their row: if w*_i is, within f_lh, the
% smallest (largest) value of row i over the bounds, each variable of the
% row lies at the bound that attains it, and a solver value within its
% tolerance (t_v) of that bound is set there (i_fix, v_fix);
% coefficients below sqrt(eps) of the row's largest count as 0
i_fix = zeros(0, 1); v_fix = zeros(0, 1);
if ~isempty(A_k)
    n = size(A_k, 2); m = size(A_k, 1);
    a_big = A_abs > sqrt(ep) * max(A_abs, [], 2);
    pos = A_k > 0;
    LB = repmat(lb_u.', m, 1); UB = repmat(ub_u.', m, 1);
    v_lo = UB; v_lo(pos) = LB(pos);                    % attains the minimum
    v_hi = LB; v_hi(pos) = UB(pos);                    % the maximum
    i_lo = ~any(a_big & ~isfinite(v_lo), 2);
    i_hi = ~any(a_big & ~isfinite(v_hi), 2);
    f0 = v_lo; f0(~isfinite(f0)) = 0;
    r_lo = sum(a_big .* A_k .* f0, 2);
    f0 = v_hi; f0(~isfinite(f0)) = 0;
    r_hi = sum(a_big .* A_k .* f0, 2);
    % f_lh: the rounding of the row's own terms, plus its part of w* on the
    % coefficients that count as 0, plus its floor
    f_lh = eps_r * t_row + sum(~a_big .* A_abs .* abs(u_hat).', 2) + ...
           p2_('flrow', P, u_hat);
    f_lo = i_lo & (w - r_lo <= f_lh);
    f_hi = i_hi & (r_hi - w <= f_lh) & ~f_lo;
    M_lo = a_big & repmat(f_lo, 1, n);
    M_hi = a_big & repmat(f_hi, 1, n);
    v_all = NaN(m, n);
    v_all(M_lo) = v_lo(M_lo);
    v_all(M_hi) = v_hi(M_hi);
    v_min = min(v_all, [], 1).';
    v_max = max(v_all, [], 1).';
    i_fix = ix_(~isnan(v_min) & v_min == v_max);
    v_fix = v_min(i_fix);
end
% the clipped anchor and its distance to the bounds, within the tolerance
% of its own size plus the rounding of u0 = A_k^+*b, 30*eps*(|V_k|*S_k^-1*
% |U_k|'*|b|)_j (1.0.1: tolerance*s_u)
u_c = min(max(u0, lb_u), ub_u);
d_a = max(max(lb_u - u0, u0 - ub_u), 0);
a_in = all(d_a <= tol * abs(u0) + ...
                  eps_r * (P.Va * ((P.Ua.' * abs(b_r)) ./ s_k)));
polished = false;
s_fin = 'optimal';
z_diag = isequal(Z, diag(diag(Z)));
% the anchor, without a solver: every row within tolerance + 30*eps of its
% own terms plus its floor (1.0.1: ||A_k*u0 - w*||_2 <= tolerance*f)
if a_in && p2_('esol', P, u_c) <= tol_a && p2_('rrow', P, u_c, tol + eps_r) <= 1
    z_fin = u_c;
    solver = 'none (anchor feasible)';
    kept = true;
elseif isempty(A_k)
    % no rows or no columns: the objective is separable, and the clipped
    % anchor is the exact minimizer
    z_fin = u_c;
    solver = 'none (no equality rows)';
    kept = true;
else
    % the exact minimizer by the dual semismooth Newton method, in the
    % correction y = (u - u_hat)/s_d from the bounded Step 1 fit u_hat,
    % which meets every row: the rows become V_k'*y = 0, and the errors
    % scale with the correction; the bounds are not scaled (as for OSQP),
    % so that the tolerance of each unknown is sqrt(tolerance) times
    % max(|u_hat_j|, s_d) (t_v)
    solver = 'dual Newton (MATLAB)';
    s_try = max(abs(u_hat), s_d);
    t_v = sqrt(tol) * s_try;
    % the program is solved twice: with the exact bounds and with each
    % bound relaxed by 1e-10*max(|u_hat_j|, s_d), the accuracy that pyclsp
    % and rclsp ask of OSQP (eps_abs = eps_rel = 1e-10, in units of the
    % correction) times the size of the variable, since OSQP returns
    % points that cross a bound within it (not for lb = ub or the
    % variables held at a bound by their row): where a bound blocks a
    % direction only by rounding, the exact minimizer is zhat and the
    % relaxed one that of rclsp. The relaxed point is kept only if it
    % crosses no bound by more than sqrt(eps) times its move s_d*||y||_inf,
    % if its objective (clipped, verified and polished as the other) is
    % lower by more than f_tol, or if the exact one fails
    hv = false(size(u_hat)); hv(i_fix) = true;
    r_1 = '-'; p_2 = false; f_1 = Inf;
    z_1 = u_hat; s_1 = ''; p_1 = false;
    for pass = 1:2
        reason = '';
        pol = false;
        z_fin = u_hat;
        lb_y = (lb_u - u_hat) / s_d;                   % (an unbounded side
        ub_y = (ub_u - u_hat) / s_d;                   % or beyond the range)
        if pass == 2
            rl = ~(lb_u >= ub_u | hv);
            e_b = 1e-10 * max(abs(u_hat), s_d) / s_d;
            lb_y(rl) = lb_y(rl) - e_b(rl);
            ub_y(rl) = ub_y(rl) + e_b(rl);
        end
        [y, ok, reason, s_fin] = step2_(V_k.', (u0 - u_hat) / s_d, lb_y, ...
                                        ub_y, u_hat, s_d, P);
        if pass == 2 && ok && isempty(r_1)             % worth a full check?
            z_fin = u_hat + s_d * y;                   % (largest crossing)
            e_b = max([lb_u - z_fin; z_fin - ub_u; 0]);
            if e_b > sqrt(ep) * s_d * max([abs(y); 0]), break; end
            z_fin = H('in_Z', Z, min(max(z_fin, lb_u), ub_u));
            if ~(sum((z_fin - u0).^2) < f_1 - f_tol), break; end
        end
        if ok
            z_fin = u_hat + s_d * y;                   % u = u_hat + s_d*y
            near = abs(z_fin(i_fix) - v_fix) <= t_v(i_fix);
            z_fin(i_fix(near)) = v_fix(near);
            % largest ratio of a bound's crossing to its tolerance
            e_b = max(max(max(lb_u - z_fin, z_fin - ub_u), 0) ./ t_v);
            z_fin = H('in_Z', Z, min(max(z_fin, lb_u), ub_u));
            if e_b > 1
                reason = sprintf(['verification failed: a bound is ' ...
                    'crossed by %s times its tolerance'], H('fmt', e_b));
            end
            e_s = p2_('esol', P, z_fin);               % in units of u
            if isempty(reason) && e_s > tol_v
                reason = sprintf(['verification failed: ||A_k^+*(A_k*z - ' ...
                    'w*)||_2 = %s > tol_v = %s'], H('fmt', e_s), ...
                    H('fmt', tol_v));
            end
            f_fin = sum((z_fin - u0).^2);              % not worse than zhat
            if isempty(reason) && f_fin > f_hat + f_tol
                reason = sprintf(['objective %.6g exceeds that of ' ...
                                  'zhat, %.6g'], f_fin, f_hat);
            end
        end
        if isempty(reason)
            % polish on the active set, every row within its own terms
            % (plus its floor); the tolerances of each unknown in its own
            % size (s_try)
            [pol, z_fin] = polish_(A_k, U_k, w, u0, z_fin, lb_u, ub_u, ...
                                   tol * s_try, t_v, Inf, f_tol, tol, P);
        end
        if isempty(reason) && z_diag
            % the exact polish, kept if every row is met in its own terms,
            % it passes the checks above and it is not worse
            [ok_p, z_p] = polish_en_(A_k, w, z_fin, u0, lb_u, ub_u, P);
            if ok_p
                z_p = H('in_Z', Z, min(max(z_p, lb_u), ub_u));
                if p2_('rowratio', P, z_p) <= 1 && ...
                        p2_('esol', P, z_p) <= tol_v && ...
                        sum((z_p - u0).^2) <= sum((z_fin - u0).^2) + f_tol
                    z_fin = z_p;
                    pol = true;
                end
            end
        end
        % every row of the polished point, else the fallback
        if isempty(reason), r_f = p2_('rrow', P, z_fin, sqrt(tol));
        else, r_f = 0; end
        if r_f > 1
            reason = sprintf(['verification failed: a row of A_k*z = w* ' ...
                'is unmet by %s times its tolerance'], H('fmt', r_f));
        end
        if pass == 2
            p_2 = isempty(reason) && (~isempty(r_1) || ...
                  sum((z_fin - u0).^2) < f_1 - f_tol);
            break;
        end
        z_1 = z_fin; s_1 = s_fin; r_1 = reason; p_1 = pol;
        if isempty(reason), f_1 = sum((z_fin - u0).^2); else, f_1 = Inf; end
    end
    if ~p_2                                            % the exact bounds
        z_fin = z_1; s_fin = s_1; reason = r_1; pol = p_1;
    end
    polished = pol;
    kept = isempty(reason);
end
if kept                                                % common final check
    reason = '';
    e_s = p2_('esol', P, z_fin);
    r_f = p2_('rrow', P, z_fin, sqrt(tol));
    if e_s > tol_v
        reason = sprintf(['final verification failed: ||A_k^+*(A_k*z - ' ...
            'w*)||_2 = %s > tol_v = %s'], H('fmt', e_s), H('fmt', tol_v));
    end
    % every row, also a small one next to large ones, within sqrt(tolerance)
    % of its terms plus its floor (zhat meets them all: w* = A_k*zhat)
    if isempty(reason) && r_f > 1
        reason = sprintf(['final verification failed: a row of A_k*z = w* ' ...
            'is unmet by %s times its tolerance'], H('fmt', r_f));
    end
end
end

function [lb, ub] = bounds_(bounds, n_x)
% bounds as n_x x 1 vectors: empty, a 1 x 2 [lo hi] or an n_x x 2 matrix
% (-Inf/Inf: an unbounded side; NaN, lo > hi, lo = Inf or hi = -Inf, which
% admit no finite value, are errors; a complex endpoint, also with a zero
% imaginary part, has its own message)
msg = sprintf(['bounds must be empty, a [lo hi] pair, or an %d x 2 (or ' ...
               '1 x 2) matrix of [lo hi] pairs with lo <= hi.'], n_x);
if isempty(bounds)
    lb = -Inf(n_x, 1); ub = Inf(n_x, 1);
    return;
end
if isnumeric(bounds) && ~isreal(bounds)
    error('mclspl2:input', 'bounds must be real, not complex.');
end
if ~((isnumeric(bounds) || islogical(bounds)) && ismatrix(bounds) && ...
        size(bounds, 2) == 2 && ...
        (size(bounds, 1) == 1 || size(bounds, 1) == n_x)) || ...
        any(isnan(bounds(:))) || any(bounds(:, 1) > bounds(:, 2)) || ...
        any(bounds(:, 1) == Inf) || any(bounds(:, 2) == -Inf)
    error('mclspl2:input', '%s', msg);
end
lb = full(double(bounds(:, 1))) .* ones(n_x, 1);
ub = full(double(bounds(:, 2))) .* ones(n_x, 1);
end

function d = dcol_(AZ, scale)
% column factors of the scaling D = diag(d): 1/||(A*Z)_j||_2 (range-safe
% lengths; 1 for a zero column) if scale, else 1
if ~scale
    d = ones(size(AZ, 2), 1);
    return;
end
c = helpers_('colnorm', AZ);
d = 1 ./ (c + (c <= 0));
end

function c = rtol_(model, A)
% relative singular-value cutoff of A_k: sqrt(max(m, n)*eps) for rcond =
% false (m: the rows that are not exactly zero), tolerance for true, else
% rcond
if islogical(model.rcond) && ~model.rcond
    c = sqrt(max(size(A)) * eps);
elseif islogical(model.rcond)
    c = model.tolerance;
else
    c = double(model.rcond);
end
end

function s = svd_vals_(X)
if isempty(X), s = zeros(0, 1); else, s = svd(X); end
end

function x = refine_(A, b, L1, s, L2)
% least-squares solution x = L2*((L1*b) ./ s) of A*x ~ b, refined once: the
% residual of every row is solved again, and the correction is kept if no
% row's residual grows by more than its rounding, 10*eps*(n_i + 1)*(|A|*
% |x| + |b|)_i (n_i: the nonzero coefficients of row i), and x stays
% finite; the correction lies in the range of the map
x = L2 * ((L1 * b) ./ s);
r_0 = b - A * x;
x_1 = x + L2 * ((L1 * r_0) ./ s);
if ~all(isfinite(x_1)), return; end
if isempty(b), x = x_1; return; end
r_1 = b - A * x_1;
t = abs(A) * abs(x_1) + abs(b);
if all(abs(r_1) <= abs(r_0) + 10 * eps * (sum(A ~= 0, 2) + 1) .* t)
    x = x_1;
end
end

function warn_range_(A, u, b)
% a warning if, in a connected block of A (its exact nonzeros), the scales
% of the rows (|A|*|u| + |b|)_i differ by more than 1e12 (the supported
% range); a row counts if b_i ~= 0 or its terms exceed the rounding level
% 30*eps of the block's largest row (a zero total of cells at 0 is no
% small row)
if isempty(A), return; end
[k, lab] = components_(A);
a_u = abs(A) * abs(u);
b_a = abs(b);
t = a_u + b_a;
top = zeros(k, 1);
low = Inf(k, 1);
for i = 1:size(A, 1)
    if lab(i), top(lab(i)) = max(top(lab(i)), t(i)); end
end
use = false(size(A, 1), 1);
for i = 1:size(A, 1)
    if ~lab(i), continue; end
    use(i) = t(i) > 0 && (b_a(i) > 0 || a_u(i) > 30 * eps * top(lab(i)));
    if use(i), low(lab(i)) = min(low(lab(i)), t(i)); end
end
if ~any(use), return; end
ok = isfinite(low) & low > 0;
rate = max([top(ok) ./ low(ok); 1]);
if rate > 1e12
    warning('mclspl2:warn', ['the rows of a connected block of A differ in ' ...
            'scale by a factor of %.1e (> 1e+12): its small rows are met ' ...
            'only to the rounding of its large ones, and their fit may be ' ...
            'inaccurate'], rate);
end
end
