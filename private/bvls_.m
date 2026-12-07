function [z, fixed, fixed_at, status, e_z] = bvls_(A, b, lb, ub, free, ...
                                                   tolerance, limit, U, noise)
% BVLS_ min ||b - A*z||_2 s.t. lb <= z <= ub (bounded-variable least
% squares, Lawson-Hanson / Stark-Parker) on the variables with free = true
% (the others stay at 0). Each pass solves the least-squares problem on the
% free columns (in the basis U of the range of A, refined once in the rows
% of A), steps toward it up to the first blocking bound and releases the
% fixed component with the largest KKT violation above the rounding level
% of its gradient. Every tolerance is per variable or row, in its own terms
% (lv_): t_i = (|A|*|z| + |b|)_i and its rounding level e_i = 10*eps*((n_i
% + 1)*t_i + (|A|*sigma)_i), plus 30*eps*(noise*|z|)_i for a truncated A
% (noise = |U_k|*S_k*|V_k|'; n_i: the entries of row i above the noise of
% A; sigma_j: the size of z_j in its largest row). The gradient per unit
% length of column j (relative to the longest one, w_j) is released above
% f_j = (|A|'*e)_j / w_j and accepted within tol_j = max(tolerance*(|A|'*
% t)_j / w_j, f_j); the bound tolerance of z_j is tolerance times its size
% in its smallest row, min_i t_i / |a_ij|, at least min_i e_i / |a_ij|: a
% step beyond it is interpolated to the first blocking bound, a step within
% it is clipped, and a component whose clipping changes a row of A*z by
% more than e_i is fixed there and the free set solved again.
% A repeated active set (a cycle) whose point passes the KKT check ends
% with 'converged'. A cycle at a point that fails it, `limit` passes or a
% failed check lead to the fallback (the counterpart of the BVLS solver
% fallback of rclsp and pyclsp, as in Stata's clspl2): the active set is
% continued for up to 10*n more passes with Bland's rule (the first
% violated component is released) and verified in the same way ('bvls
% fallback', with a warning); if it fails as well, the last feasible
% estimate is kept ('not converged: <reason>', with a warning).
n = size(A, 2);
m = size(A, 1);
ep = eps;
var = free & (lb < ub);                                % movable components
F = var & (isinf(lb) | isinf(ub) | ((lb < 0) & (ub > 0)));
z = zeros(n, 1);
z(free) = min(max(0, lb(free)), ub(free));
fixed_at = double(free & ~F);
for j = 1:n                                            % feasible start
    if var(j) && ~F(j)
        if abs(lb(j)) <= abs(ub(j)), z(j) = lb(j); else, z(j) = ub(j); end
    end
end
c_n = helpers_('colnorm', A);                          % column lengths: the
mx = max([c_n; realmin]);                              % gradient per unit
c_w = (c_n > 0) .* (c_n / mx) + (c_n <= 0);            % length of column j
% the terms of each row, their rounding level and the size of each
% component in its largest row (lv_)
A_abs = abs(A);
a_pos = A_abs > 0;
n_r = sum(A_abs > max(m, n) * ep * max([A_abs(:); 0]), 2) + 1;
if m, a_sig = A_abs > sqrt(ep) * max(A_abs, [], 1);
else, a_sig = false(0, n); end
A_sig = A_abs + ~a_sig;
visited = {};
reason = 'iteration_limit';
k_rel = [];
bland = false;
phase = 1;
n_max = max(1, limit);
n_pass = 0;
broke = false;
while n_pass < n_max
    n_pass = n_pass + 1;
    % least-squares step on F, up to the first blocking bound
    while any(F)
        zs = z;
        iF = ix_(F); iN = ix_(~F);
        P_F = helpers_('pinv', U.' * A(:, iF));
        if isempty(iN), rhs = b; else, rhs = b - A(:, iN) * z(iN); end
        zs(iF) = refine_cols_(A(:, iF), rhs, U.', P_F);
        [t_r, e_r] = lv_(A_abs, b, zs, n_r, a_sig, A_sig, noise);
        tb = max(tolerance * minr_(a_pos, A_abs, t_r), ...
                 minr_(a_pos, A_abs, e_r));
        lo = F & (zs < lb - tb);
        hi = F & (zs > ub + tb);
        if ~any(lo | hi)
            % within tol_b of a bound: clipped; if the clip changes a row of
            % A*z by more than its rounding level, |a_ij|*|zs_j - bound| >
            % e_i(zs), also fixed there, and the free set is solved again
            % (1.0.1 left it free, the others off their optimum: rows x1 =
            % -1, x2 = 1, x1 + x2 = 0, x3 = 1e8 and x >= 0 gave x2 = 1
            % instead of 0.5)
            d_z = max(max(lb - zs, zs - ub), 0);
            out = F & any(A_abs .* d_z.' > e_r, 1).';
            z(iF) = min(max(zs(iF), lb(iF)), ub(iF));
            if ~any(out), break; end
            F = F & ~out;
            fixed_at(out) = n_pass;
            continue;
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
    % KKT conditions with the column-weighted gradient (a short column with
    % a small raw gradient can still fit b), else release the largest
    % violation above the rounding level of its gradient
    g = (A.' * (A * z - b)) ./ c_w;
    [t_r, e_r] = lv_(A_abs, b, z, n_r, a_sig, A_sig, noise);
    f_j = (A_abs.' * e_r) ./ c_w;
    tol_j = max(max(tolerance * (A_abs.' * t_r) ./ c_w, f_j), realmin);
    kkt = -Inf(n, 1);
    at_lb = var & ~F & (z == lb);
    at_ub = var & ~F & (z == ub) & ~at_lb;
    kkt(at_lb) = -g(at_lb);
    kkt(at_ub) = g(at_ub);
    if ~any(kkt > f_j)
        v_k = kkt_(z, g, var, lb, ub);                 % full KKT check
        e_z = max([v_k; 0]);
        r_z = max([v_k ./ tol_j; 0]);
        if r_z <= 1
            [fixed, status] = done_(free, F, phase, reason, n_pass);
            return;
        end
        if phase == 1
            reason = sprintf(['KKT error %s, %.3g times its componentwise ' ...
                              'tolerance'], helpers_('fmt', e_z), r_z);
        end
        broke = true;
        break;                                         % (no fallback)
    end
    if bland
        k_rel = find(kkt > f_j, 1);
    else
        v = kkt; v(~(kkt > f_j)) = -Inf;
        [~, k_rel] = max(v);
    end
    F(k_rel) = true;
    fixed_at(k_rel) = 0;
    key = [sprintf('%d', F), ',', sprintf('%.17g,', z .* ~F)];
    if any(strcmp(visited, key))
        F(k_rel) = false;                              % last feasible point
        fixed_at(k_rel) = n_pass;
        v_k = kkt_(z, g, var, lb, ub);
        if max([v_k ./ tol_j; 0]) <= 1                 % accepted as above
            e_z = max([v_k; 0]);
            [fixed, status] = done_(free, F, phase, reason, n_pass);
            return;
        end
        if phase == 2, broke = true; break; end
        % the fallback: Bland's rule from the last feasible point
        reason = 'cycle';
        phase = 2;
        bland = true;
        n_max = n_pass + 10 * n;
        visited = {};
        continue;
    end
    visited{end + 1} = key;                            %#ok<AGROW>
    if n_pass == n_max && phase == 1                   % the fallback: the
        phase = 2;                                     % active set continued
        bland = true;                                  % with Bland's rule
        n_max = n_pass + 10 * n;
        visited = {};
    end
end
if ~broke && ~isempty(k_rel) && F(k_rel)
    F(k_rel) = false;                                  % last feasible point
    fixed_at(k_rel) = n_pass;
end
g = (A.' * (A * z - b)) ./ c_w;
e_z = max([kkt_(z, g, var, lb, ub); 0]);
if phase == 2
    extra = '; continued with Bland''s rule: no verified point';
else
    extra = '';
end
warning('mclspl2:warn', ['Bounded least-squares active set did not ' ...
        'converge (%s%s); the last feasible estimate is kept'], reason, extra);
fixed = free & ~F;
status = ['not converged: ' reason];
end

function [fixed, status] = done_(free, F, phase, reason, n_pass)
fixed = free & ~F;
if phase == 1
    status = 'converged';
else
    status = 'bvls fallback';
    warning('mclspl2:warn', ['Bounded least-squares active set did not ' ...
            'converge (%s); the active set was continued with Bland''s ' ...
            'rule (%d passes)'], reason, n_pass);
end
end

function [t_r, e_r] = lv_(A_abs, b, z, n_r, a_sig, A_sig, noise)
% the terms of each row of A*z - b, t_r = |A|*|z| + |b|, and their rounding
% level e_r = 10*eps*(n_r .* t_r + |A|*sigma) (+ 30*eps*noise*|z| for a
% truncated A), sigma_j = max_i t_r,i / |a_ij| over the entries above
% sqrt(eps) of the largest of column j (0 in no row)
t_r = A_abs * abs(z) + abs(b);
if size(A_abs, 1)
    sig = max((a_sig .* t_r) ./ A_sig, [], 1).';
else
    sig = zeros(size(A_abs, 2), 1);
end
e_r = 10 * eps * (n_r .* t_r + A_abs * sig);
if ~isempty(noise), e_r = e_r + 30 * eps * (noise * abs(z)); end
end

function v = kkt_(z, g, var, lb, ub)
% KKT violation of each component: -g at a lower bound, g at an upper
% bound, |g| inside, 0 if not movable
v = abs(g);
at_l = z <= lb;
at_u = z >= ub & ~at_l;
v(at_l) = -g(at_l);
v(at_u) = g(at_u);
v(~var) = 0;
end

function r = minr_(a_pos, A_abs, v)
% min_i v_i / |a_ij| over the entries a_ij ~= 0 of column j (0 in no row):
% the size of a component in its smallest row
if ~size(a_pos, 1)
    r = zeros(size(a_pos, 2), 1);
    return;
end
R = v ./ (A_abs + ~a_pos);
R(~a_pos) = Inf;
r = min(R, [], 1).';
r(isinf(r)) = 0;
end

function x = refine_cols_(A, b, L1, P)
% least-squares solution x = P*(L1*b) of A*x ~ b refined once in the rows
% of A (see refine_ in solve_core_)
x = P * (L1 * b);
r_0 = b - A * x;
x_1 = x + P * (L1 * r_0);
if ~all(isfinite(x_1)), return; end
if isempty(b), x = x_1; return; end
r_1 = b - A * x_1;
t = abs(A) * abs(x_1) + abs(b);
if all(abs(r_1) <= abs(r_0) + 10 * eps * (sum(A ~= 0, 2) + 1) .* t)
    x = x_1;
end
end
