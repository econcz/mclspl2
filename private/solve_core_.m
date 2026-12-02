function model = solve_core_(model, o)
% SOLVE_CORE_ The two steps of CLSP at alpha = 1 (see clsp.m); `o` is the
% struct of options. Step 2, min ||u - u0||^2 s.t. A_k*u = w*, the bounds,
% is solved exactly by a semismooth Newton method on its dual.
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
            (isnumeric(v) && (v == 0 || v == 1)))))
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
% kept for the refits of corr ([]: the internal cutoff)
model.cond_tolerance = double(o.cond_tolerance);

% (A), (b) Construct a conformable canonical form for the CLSP estimator
zd = ~isempty(o.zero_diagonal) && logical(o.zero_diagonal);
if ~isempty(o.C) || ~isempty(o.M) || (~isempty(o.m) && ~isempty(o.p)) || ...
        (isnumeric(o.C) && size(o.C, 2) > 0) || ...
        (isnumeric(o.M) && size(o.M, 2) > 0)
    model = canonize_(model, o.problem, o.C, o.S, o.M, o.b, o.m, o.p, ...
                      o.i, o.j, zd);
elseif isempty(model.A_base)
    error('mclspl2:input', 'At least one of C, M, m, or p must be provided.');
elseif ~isempty(o.b)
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
m = model.spec.m; p = model.spec.p;                    % dimensions of X
k = model.C_idx(1); n_x = model.C_idx(2);

% (zhat) (Iterated if r > 1) first-step estimate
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
            isfinite(v) && ...
            v >= 0 && v < 1)))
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
    model.iteration_limit = double(v);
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
% an absolute test: the entries of a projector are at most 1 in absolute
% value, and a relative term of 1e-5 accepted, e.g. Z = 0.999995 for
% tolerance 1e-12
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
if size(model.A, 1) > k, r_max = r; else, r_max = 1; end
nrmse_prev = NaN;
for n_iter = 1:r_max
    if n_iter > 1                                      % construct Q and Z
        nrmse_prev = H('nrmse', model.b - model.A * model.zhat, model.b);
        rows = (k + 1):size(model.A, 1);
        Mx = model.A(rows, 1:n_x) * model.zhat(1:n_x);
        e = model.b(rows) - Mx;                        % e_M = b_M - M*x
        e(abs(e) <= model.tolerance * max(norm(model.b), norm(Mx))) = 0;
        Q = diag(-sign(e));
        model.A = [model.A_base(:, 1:S_idx(2)), [zeros(k, size(Q, 2)); Q]];
        Z_delta = size(model.A, 2) - size(model.Z, 1);
        if Z_delta > 0                                 % augment Z by I
            model.Z = blkdiag(model.Z, eye(Z_delta));
            lb_z = [lb_z; -Inf(Z_delta, 1)];
            ub_z = [ub_z;  Inf(Z_delta, 1)];
        end
    end
    % (optional) column scaling D = diag(d), u = D^-1 * z
    AZ = model.A * model.Z;
    if model.scale
        d = sqrt(sum(AZ.^2, 1)).';
        d(d <= 0) = 1;
        d = 1 ./ d;
    else
        d = ones(size(model.A, 2), 1);
    end
    lb_u = lb_z ./ d; ub_u = ub_z ./ d;
    % A_k: A*Z*D with the singular values below the cutoff set to zero
    AZd = AZ .* d.';
    if isempty(AZd)
        U = zeros(size(AZd, 1), 0); sv = zeros(0, 1);
        V = zeros(size(AZd, 2), 0);
    else
        [U, Sg, V] = svd(AZd, 'econ');
        sv = diag(Sg);
    end
    if islogical(model.rcond) && ~model.rcond
        cut = sqrt(max(size(model.A)) * eps);
    elseif islogical(model.rcond)
        cut = model.tolerance;
    else
        cut = model.rcond;
    end
    keep = sv > cut * max([sv; 0]);
    U_k = U(:, keep); V_k = V(:, keep);
    s_k = reshape(sv(keep), [], 1);                    % 0 x 1 if rank 0
    if all(keep), A_k = AZd; else, A_k = (U_k .* s_k.') * V_k.'; end
    model.rank = sum(keep);
    model.sv_discarded = sv(~keep);
    u0 = H('in_Z', model.Z, V_k * ((U_k.' * model.b) ./ s_k));
    model.zhat0 = d .* u0;
    % the bound tolerance tolerance*max|b| / max|A*Z| in units of z
    a_max = max([abs(AZ(:)); 0]);
    if a_max <= 0, a_max = 1; end
    % no floor of 1: a table in units of 1e-9 is fitted as in units of 1
    s_z = max([abs(model.b); 0]) / a_max;
    if ~(isfinite(s_z) && s_z > 0), s_z = 1; end
    if bounded
        [u_hat, fixed, fixed_at, s_step1, e_step1] = bvls_(A_k, model.b, ...
            lb_u, ub_u, diag(model.Z) > 0.5, model.tolerance, ...
            model.iteration_limit, U_k, model.tolerance * s_z ./ d);
    else
        u_hat = u0;
        fixed = false(size(model.A, 2), 1);
        fixed_at = zeros(size(model.A, 2), 1);
        s_step1 = 'converged';
        e_step1 = max([abs(A_k.' * (A_k * u_hat - model.b)); 0]);
    end
    model.zhat = min(max(H('in_Z', model.Z, d .* u_hat), lb_z), ub_z);
    model.nrmse = H('nrmse', model.b - model.A * model.zhat, model.b);
    model.r = n_iter;
    if n_iter > 1 && (model.nrmse == nrmse_prev || ...
            abs(model.nrmse - nrmse_prev) < model.tolerance || ...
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

% (z) Final solution (if available), or set model.z = model.zhat
if ~isempty(o.final), model.final = logical(o.final); end
model.alpha = 1;                                       % Ridge (l2)
w = [];
st = struct('step1', s_step1, 'rho', 'skipped', 'final', 'skipped', ...
            'solver', '', 'polish', '', 'tol_v', NaN, ...
            'kkt_error', e_step1, 'bound_error', NaN, 'eq_error', NaN, ...
            'scale', model.scale);
if model.final
    w = A_k * u_hat;                                   % A_k*u0 if unbounded
    if bounded, st.rho = 'bvls'; else, st.rho = 'pinv'; end
    model.rho = norm(model.b - w);
    n_b = norm(model.b);
    f_eq = max(n_b, norm(abs(A_k) * abs(u_hat)));      % scale of the terms
    if f_eq > 0, f_b = min(max(1, n_b), f_eq); else, f_b = max(1, n_b); end
    s_u = max([abs(u_hat); 0]);                        % scale of u
    if ~(s_u > 0 && isfinite(s_u)), s_u = max([abs(u0); 0]); end
    if ~(s_u > 0 && isfinite(s_u)), s_u = 1; end
    d_u = min(max(u_hat, lb_u), ub_u) - u0;
    f_hat = d_u.' * d_u;                               % zhat is feasible
    f_tol = sqrt(model.tolerance) * max(f_hat, model.tolerance * (s_u + s_u^2));
    tol_v = sqrt(model.tolerance) * s_u;               % bounds (units of u)
    tol_a = model.tolerance * s_u;
    tol_ve = sqrt(model.tolerance) * f_b;              % ||A_k*z - w*|| (b)
    tol_ae = model.tolerance * f_b;
    st.tol_v = tol_v;
    st.polish = 'n/a';
    % anchor: a feasible u0 has an objective of 0, i.e. is optimal
    u_c = min(max(u0, lb_u), ub_u);
    e_b = max([lb_u - u0; u0 - ub_u; 0]);
    e_w = max(norm(A_k * u0 - w), norm(A_k * u_c - w));
    if model.rank, e_s = norm(V_k.' * (u_c - u_hat)); else, e_s = 0; end
    reason = '';
    if e_w <= tol_ae && e_b <= tol_a && e_s <= tol_a
        z_fin = u_c;
        st.solver = 'none (anchor feasible)';
    else
        % the exact minimizer: dual semismooth Newton, V_k'*u = V_k'*u_hat
        st.solver = 'dual Newton (MATLAB)';
        [z_fin, ok, reason] = step2_(V_k.', V_k.' * u_hat, u0, lb_u, ub_u, s_u, u_hat);
        if ok
            e_b = max([lb_u - z_fin; z_fin - ub_u; 0]);
            z_fin = H('in_Z', model.Z, min(max(z_fin, lb_u), ub_u));
            e_w = norm(A_k * z_fin - w);
            e_s = 0;
            if model.rank, e_s = norm(V_k.' * (z_fin - u_hat)); end
            d_u = z_fin - u0;
            f_fin = d_u.' * d_u;                       % not worse than zhat
            if ~(e_w <= tol_ve && e_b <= tol_v)
                reason = sprintf(['verification failed: ||A_k*z - w*||_2 ' ...
                    '= %s (tol %s), bound violation = %s, tol_v = %s'], ...
                    H('fmt', e_w), H('fmt', tol_ve), H('fmt', e_b), ...
                    H('fmt', tol_v));
            elseif e_s > tol_v
                reason = sprintf(['verification failed: ||A_k^+*(A_k*z - ' ...
                    'w*)||_2 = %s > tol_v = %s'], H('fmt', e_s), ...
                    H('fmt', tol_v));
            elseif f_fin > f_hat + f_tol
                reason = sprintf('objective %s exceeds that of zhat, %s', ...
                    H('fmt', f_fin), H('fmt', f_hat));
            end
        end
    end
    if isempty(reason)
        model.z = min(max(H('in_Z', model.Z, d .* z_fin), lb_z), ub_z);
        st.final = 'optimal';
        model.nrmse = H('nrmse', model.b - model.A * model.z, model.b);
    else
        warning('mclspl2:warn', 'Step 2 failed (%s); falling back to zhat', ...
                reason);
        model.z = model.zhat;
        st.final = ['fallback: ' reason];
    end
    st.eq_error = norm(A_k * (model.z ./ d) - w);
else
    model.z = model.zhat;
    model.rho = NaN;
end
model.residual = norm(model.b - model.A * model.z);
st.bound_error = max([lb_z - model.z; model.z - ub_z; 0]);
model.status = st;

% (x), (y) Variable and slack components of z
model.x = H('rowmajor', model.z(1:n_x), m, p);
model.y = model.z(n_x + 1:end);

% (kappaC), (kappaB), (kappaA) Condition numbers
C_canon = model.A(1:k, :);
model.kappaC = H('cond', C_canon, o.cond_tolerance);
model.kappaB = H('cond', model.A * H('pinv', C_canon), o.cond_tolerance);
model.kappaA = H('cond', model.A, o.cond_tolerance);

% (r2_partial), (nrmse_partial) M-block-based statistics
model.r2_partial = NaN;
model.nrmse_partial = NaN;
if size(model.A, 1) > k
    rows = (k + 1):size(model.A, 1);
    b_M = model.b(rows);
    res = b_M - model.A(rows, 1:n_x) * model.z(1:n_x);
    model.r2_partial = H('r2', res, b_M);
    model.nrmse_partial = H('nrmse', res, b_M);
end

% (z_lower), (z_upper) Condition-weighted sensitivity band
n_b = norm(model.b);
if n_b > 0 && isfinite(model.kappaA)
    dz = abs(model.z) * ...
         (model.kappaA * norm(model.b - model.A * model.z) / n_b);
else
    dz = Inf(size(model.z));                           % b = 0: unbounded
end
model.z_lower = model.z - dz;
model.z_upper = model.z + dz;
model.x_lower = H('rowmajor', model.z_lower(1:n_x), m, p);
model.x_upper = H('rowmajor', model.z_upper(1:n_x), m, p);
model.y_lower = model.z_lower(n_x + 1:end);
model.y_upper = model.z_upper(n_x + 1:end);
end

function [lb, ub] = bounds_(bounds, n_x)
% bounds as n_x x 1 vectors: empty, a 1 x 2 [lo hi] or an n_x x 2 matrix
% (-Inf/Inf: an unbounded side; NaN is an error)
msg = sprintf(['bounds must be empty, a [lo hi] pair, or an %d x 2 (or ' ...
               '1 x 2) matrix of [lo hi] pairs with lo <= hi.'], n_x);
if isempty(bounds)
    lb = -Inf(n_x, 1); ub = Inf(n_x, 1);
    return;
end
if ~(isnumeric(bounds) && isreal(bounds) && size(bounds, 2) == 2 && ...
        (size(bounds, 1) == 1 || size(bounds, 1) == n_x)) || ...
        any(isnan(bounds(:))) || any(bounds(:, 1) > bounds(:, 2))
    error('mclspl2:input', '%s', msg);
end
lb = full(double(bounds(:, 1))) .* ones(n_x, 1);
ub = full(double(bounds(:, 2))) .* ones(n_x, 1);
end

function [z, fixed, fixed_at, status, e_z] = bvls_(A, b, lb, ub, free, ...
                                                   tolerance, limit, U, tol_b)
% min ||b - A*z|| s.t. lb <= z <= ub (bounded-variable least squares,
% Lawson-Hanson / Stark-Parker), verified by the KKT conditions; beyond the
% iteration limit, the active set is continued (the counterpart of the
% solver-based BVLS fallback of pyclsp); otherwise the last feasible
% estimate is kept with a warning
n = size(A, 2);
var = free & (lb < ub);                                % movable components
F = var & (isinf(lb) | isinf(ub) | ((lb < 0) & (ub > 0)));
z = free .* min(max(zeros(n, 1), lb), ub);
fixed_at = double(free & ~F);
for j = 1:n                                            % feasible start
    if var(j) && ~F(j)
        if abs(lb(j)) <= abs(ub(j)), z(j) = lb(j); else, z(j) = ub(j); end
    end
end
if any(b ~= 0)
    s_g = norm(A, 'fro') * norm(b);
else
    s_g = norm(A, 'fro')^2;
end
tol_g = tolerance * min(max(1, max([abs(A.' * b); 0])), s_g);
c_n = sqrt(sum(A.^2, 1)).';
mx = max([c_n; realmin]);
c_w = (c_n > 0) .* (c_n / mx) + (c_n <= 0);
visited = {};
reason = 'iteration_limit';
broke = false;
k_rel = [];
for n_pass = 1:(max(1, limit) + 10 * n)
    while any(F)                                       % least-squares step
        zs = z;
        iF = find(F); iN = find(~F);
        if isempty(iN), rhs = b; else, rhs = b - A(:, iN) * z(iN); end
        zs(iF) = helpers_('pinv', U.' * A(:, iF)) * (U.' * rhs);
        lo = F & (zs < lb - tol_b);
        hi = F & (zs > ub + tol_b);
        if ~any(lo | hi)
            z(iF) = min(max(zs(iF), lb(iF)), ub(iF));
            break;
        end
        t = Inf(n, 1);
        t(lo) = (lb(lo) - z(lo)) ./ (zs(lo) - z(lo));
        t(hi) = (ub(hi) - z(hi)) ./ (zs(hi) - z(hi));
        t_min = max(0, min(t));
        hit = t <= t_min + tolerance;                  % blocking bounds
        z(iF) = min(max(z(iF) + t_min * (zs(iF) - z(iF)), lb(iF)), ub(iF));
        z(hit & lo) = lb(hit & lo);
        z(hit & hi) = ub(hit & hi);
        F(hit) = false;
        fixed_at(hit) = n_pass;
    end
    g = (A.' * (A * z - b)) ./ c_w;                    % KKT conditions
    kkt = -Inf(n, 1);
    at_lb = var & ~F & (z == lb);
    at_ub = var & ~F & (z == ub) & ~at_lb;
    kkt(at_lb) = -g(at_lb) - tol_g;
    kkt(at_ub) =  g(at_ub) - tol_g;
    if ~any(kkt > 0)
        e_z = kkt_error_(z, g, lb, ub, var);           % full KKT check
        if e_z <= tol_g
            fixed = free & ~F;
            status = 'converged';
            if n_pass > max(1, limit)
                warning('mclspl2:warn', ['Bounded least-squares active set ' ...
                    'did not converge (iteration_limit); the active set ' ...
                    'was continued (%d passes)'], n_pass);
                status = 'bvls fallback';
            end
            return;
        end
        reason = sprintf('KKT error %s > tol_g = %s', ...
                         helpers_('fmt', e_z), helpers_('fmt', tol_g));
        broke = true;
        break;
    end
    [~, k_rel] = max(kkt);
    F(k_rel) = true;
    fixed_at(k_rel) = 0;
    key = [sprintf('%d', F), ',', sprintf('%.17g,', z .* ~F)];
    if any(strcmp(visited, key))
        reason = 'cycle';
        F(k_rel) = false;                              % last feasible point
        fixed_at(k_rel) = n_pass;
        broke = true;
        break;
    end
    visited{end + 1} = key;                            %#ok<AGROW>
end
if ~broke && ~isempty(k_rel)
    F(k_rel) = false;
    fixed_at(k_rel) = n_pass;
end
g = (A.' * (A * z - b)) ./ c_w;
e_z = kkt_error_(z, g, lb, ub, var);
warning('mclspl2:warn', ['Bounded least-squares active set did not converge ' ...
        '(%s); the last feasible estimate is kept'], reason);
fixed = free & ~F;
status = ['not converged: ' reason];
end

function e = kkt_error_(z, g, lb, ub, var)
v = abs(g);
v(z <= lb) = -g(z <= lb);
v(z >= ub & ~(z <= lb)) = g(z >= ub & ~(z <= lb));
v(~var) = 0;
e = max([v; 0]);
end

function [u, ok, reason] = step2_(B, c, u0, lb, ub, s_u, u_r)
% min ||u - u0||^2 s.t. B*u = c, lb <= u <= ub (B with orthonormal rows; u_r,
% here u_hat, a feasible point with B*u_r = c),
% solved exactly by a semismooth Newton method on the dual: u(lambda) =
% clip(u0 - B'*lambda), the gradient F(lambda) = B*u(lambda) - c. The
% direction is the regularized Newton step (B_F*B_F' + mu*I) \ F on the free
% set, mu = min(1, ||F||/s_0) with s_0 = max(s_u, ||u0||_inf) (a singular
% B_F*B_F', e.g. a solution on the bounds, still gives a direction; near the
% solution, mu -> 0 and it is the Newton step), and the step is its exact
% maximizer along the direction (the dual is piecewise quadratic: a flat
% segment is crossed to its breakpoint), safeguarded by an Armijo
% backtracking and a gradient step (a step that leaves lambda unchanged is
% rejected). If lambda stalls (when |u|, |u0| >> its own accuracy, rounding
% can lose the digits of u), the program is solved in the primal on the face
% of lambda, anchored at u_r: u_F = u_r,F + B_F^+ r + N*N'*(u0_F - u_r,F),
% r = c - B*[u_A; u_r,F], N a basis of null(B_F), kept if ||F|| shrinks.
% Converged at ||F|| <= 1e-12*s_u; an exit at ||F|| <= 1e-6*s_u is left to
% the verification of the caller. (If |u0| exceeds |u| by ~1/eps, binary64
% cannot separate the feasible points by ||u - u0||^2 nor sign their KKT
% multipliers: the face solve is then optimal on its face only.)
ok = true; reason = '';
if ~all(isfinite([u0(:); c(:); u_r(:); B(:)])) || any(isnan([lb(:); ub(:)]))
    u = u_r; ok = false;
    reason = 'non-finite input (u0, c, u_r or B)';
    return;
end
lam = zeros(size(B, 1), 1);
tolF = 1e-12 * s_u;
s_0 = max([s_u; abs(u0)]);
if size(B, 1) == 0                                     % A_k = 0: clip(u0)
    u = min(max(u0, lb), ub);
    return;
end
for it = 1:1000
    v = u0 - B.' * lam;
    u = min(max(v, lb), ub);
    F = B * u - c;
    nF = norm(F);
    if nF <= tolF, return; end
    g0 = 0.5 * (u - u0).' * (u - u0) + lam.' * F;
    iF = find((v > lb) & (v < ub));                    % free coordinates
    acc = false;
    for newton = [1, 0]
        if newton
            mu = min(1, nF / s_0);                     % regularization
            if isempty(iF)
                d = F;
            else
                BF = B(:, iF);
                Hm = BF * BF.';
                Hm = (Hm + Hm.') / 2;
                [X, L] = eig(Hm);
                L = max(diag(L), 0);
                d = (X ./ (L + mu).') * (X.' * F);
            end
        else
            d = F;                                     % gradient ascent
        end
        slope = F.' * d;
        t = exact_step_(v, B.' * d, lb, ub, slope);    % else a unit step
        if ~(t > 0 && isfinite(t)), t = 1; end
        t_min = 1e-10 * min(1, t);
        while t >= t_min
            lam1 = lam + t * d;
            if isequal(lam1, lam), break; end          % below its rounding
            u1 = min(max(u0 - B.' * lam1, lb), ub);
            F1 = B * u1 - c;
            nF1 = norm(F1);
            g1 = 0.5 * (u1 - u0).' * (u1 - u0) + lam1.' * F1;
            % Armijo ascent, or (a rounding guard) a smaller ||F|| with g
            % lower by no more than its rounding level
            if isfinite(g1) && (g1 >= g0 + 1e-4 * min(t, 1) * slope || ...
                    (g1 >= g0 - 1e-13 * max(1, abs(g0)) && nF1 < nF))
                acc = true;
                break;
            end
            t = t / 2;
        end
        if acc, break; end
        if ~newton, break; end
    end
    if ~acc, break; end
    lam = lam1;
end
v = u0 - B.' * lam;
u = min(max(v, lb), ub);
F = B * u - c;
fr = v >= lb & v <= ub & lb < ub;                     % free (closed)
if norm(F) > tolF && any(fr)                           % primal, on the face
    BF = B(:, fr);
    r = c - BF * u_r(fr);
    if ~all(fr), r = r - B(:, ~fr) * u(~fr); end
    s = svd(BF);
    [~, ~, V] = svd(BF);
    N = V(:, sum(s > max(size(BF)) * eps * max([s; 0])) + 1:end);
    u1 = u;
    u1(fr) = u_r(fr) + helpers_('pinv', BF) * r + N * (N.' * (u0(fr) - u_r(fr)));
    u1 = min(max(u1, lb), ub);
    F1 = B * u1 - c;
    if norm(F1) < norm(F), u = u1; F = F1; end
end
if norm(F) <= 1e-6 * s_u, return; end                  % verified by caller
ok = false;
reason = sprintf('dual Newton did not converge (||B*u - c||_2 = %s)', ...
                 helpers_('fmt', norm(B * u - c)));
end

function t = exact_step_(v, w, lb, ub, p)
% maximizer t > 0 of the concave phi(t) = g(lambda + t*d), phi'(0) = p > 0:
% with z(t) = v - t*w (w = B'*d), phi'(t) = p + w'*(clip(z(t)) - clip(v))
% is continuous, nonincreasing and linear between the breakpoints (z_i at
% a finite lb_i < ub_i; a fixed lb_i = ub_i has none). A bisection over the
% sorted breakpoints, with phi' evaluated exactly, finds the piece of the
% root, on which phi'' = -sum(w_i^2) over the i free there is computed
% exactly and the linear equation solved; t <= t_cap (beyond it, the
% breakpoints are dropped) and a numerically empty piece is stepped over
% (Inf: none found)
t = Inf;
if ~(p > 0 && isfinite(p)), return; end
mw = max(abs(w));
if ~(mw > 0), return; end
t_cap = min(1e300 / mw, realmax);                      % |t*w| <= 1e300
u_c = min(max(v, lb), ub);
mv = w ~= 0 & lb < ub;                                 % movable
il = mv & isfinite(lb); iu = mv & isfinite(ub);
T = [(v(il) - lb(il)) ./ w(il); (v(iu) - ub(iu)) ./ w(iu)];
T = unique(T(T > 0 & T <= t_cap & isfinite(T)));       % sorted, ties merged
lo = 0; hi = numel(T) + 1;                             % phi'(T(lo)) > 0
while hi - lo > 1                                      % phi'(T(hi)) <= 0
    j = floor((lo + hi) / 2);
    if p + w.' * (min(max(v - T(j) * w, lb), ub) - u_c) > 0
        lo = j;
    else
        hi = j;
    end
end
t0 = 0; p0 = p;
if lo > 0
    t0 = T(lo);
    p0 = p + w.' * (min(max(v - t0 * w, lb), ub) - u_c);
end
last = hi > numel(T);                                  % the last piece
if ~last
    t1 = T(hi); tm = (t0 + t1) / 2;
else
    t1 = t_cap; tm = min(t0 + max(1, t0), t_cap);
end
if ~(tm > t0 && tm < t1)                               % numerically empty
    if ~last, t = t1; end
    return;
end
z = v - tm * w;
k = sum(w(z > lb & z < ub) .^ 2);                      % -phi'' on the piece
if k > 0
    t = min(t0 + p0 / k, t1);
elseif ~last
    t = t1;
end
end
