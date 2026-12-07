function [ok, u_out] = polish_en_(B, w, u_in, u0, lb, ub, P)
% POLISH_EN_ Exact Step 2 point (alpha = 1) by a primal active-set method
% from the verified point u (the exact polish of rclsp and pyclsp): min
% ||u - u0||_2^2 s.t. B*u = w, lb <= u <= ub. Each cell is fixed (on a bound
% or on its anchor, the kink of the Elastic Net) or free. On the free set
% F, the equality problem is solved for the correction of u: its rows by
% B_F^+ (singular values of B_F below 10*max(m, n)*eps*||B||_2, the noise
% of a truncated SVD, dropped), then two passes of refinement of the rows
% and of the free conditions, each residual exact to its own terms. A step
% that would cross a bound (or the anchor) stops there and fixes that cell;
% at a full step, cells that end on (or by noise across) a bound or their
% anchor are fixed there, and then the most violated bound or anchor
% condition is released, one at a time. Rows that the free set cannot meet
% release one fixed cell in them. A repeated active set switches the
% release to Bland's rule. Every tolerance is componentwise: a row is met
% within 10*eps*(n_i + 1) of its own terms (n_i: its entries) plus fl_i; a
% cell is on a bound or its anchor within t_j, the rounding level of its
% own value and anchor plus the largest move that keeps each of its rows
% within its tolerance; a step below the rounding level of the cell does
% not block; a KKT condition holds within the rounding level of its own
% terms and of the multipliers lambda (as propagated from the free
% conditions), plus 2 times that of its cell. If lambda is not unique, it
% is shifted on the null space of B_F' by the linear program of lp_abs_.
% Fails ('cycle', 'limit', 'overfixed', 'free unmet', 'rows') with false.
ok = false;
u_out = [];
B_abs = abs(B);
m = size(B, 1);
n = size(B, 2);
ep = eps;
u = u_in;
it_max = 4 * n + 20;
% entries above the rounding noise of a truncated SVD (as in polish_)
a_tiny = max(m, n) * ep * max([B_abs(:); 0]);
big = B_abs > a_tiny;
nnz_r = sum(big, 2);
nnz_c = sum(big, 1).';
if m && n, s_cut = 10 * max(m, n) * ep * max(svd(B)); else, s_cut = 0; end
[t_b, t_u] = tcell_(B_abs, big, nnz_r, w, u0, u, P);
% fixed (lb = ub), lower, upper, anchor (kink) and free sets, a u_j within
% t_b of a bound (the nearer one) or t_u of u0_j counting as on it
fix = lb >= ub;
at_lb = ~fix & isfinite(lb) & (u - lb <= t_b) & (u - lb <= ub - u);
at_ub = ~fix & isfinite(ub) & (ub - u <= t_b) & ~at_lb;
kink = ~(fix | at_lb | at_ub) & (abs(u - u0) <= t_u);
free = ~(fix | at_lb | at_ub | kink);
s = sign(u - u0);
u(fix | at_lb) = lb(fix | at_lb);
u(at_ub) = ub(at_ub);
u(kink) = u0(kink);
seen = {};
bland = false;                                         % anti-cycling rule
need = false(n, 1);                                    % released for rows
for it = 1:it_max                                      %#ok<FXUP>
    res = w - B * u;
    er = erow_(B_abs, nnz_r, w, u, P);
    rows_ok = ~m || all(abs(res) <= er);               % rows met at u
    key = [sprintf('%d', [free; at_lb; at_ub]), '|', ...
           sprintf('%d,', s(free)), '|', sprintf('%d', rows_ok)];
    if any(strcmp(seen, key))
        % a degenerate vertex: the smallest violated index is released
        % from now on (Bland)
        if bland, return; end                          % (cycle)
        bland = true;
        seen = {};
    end
    seen{end + 1} = key;                               %#ok<AGROW>
    iF = ix_(free);
    n_F = numel(iF);
    B_F = B(:, iF);
    if n_F && m
        [U_F, S_F, V_F] = svd(B_F, 'econ');
        s_F = diag(S_F);
    else
        U_F = zeros(m, 0); s_F = zeros(0, 1); V_F = zeros(n_F, 0);
    end
    % A_k (a truncated SVD) carries noise of eps*||A_k|| in each entry
    kk = s_F > max(max(m, n_F) * ep * max([s_F; 0]), s_cut);
    U_k = U_F(:, kk);
    V_k = V_F(:, kk);
    Pm = (V_k ./ reshape(s_F(kk), 1, [])) * U_k.';     % B_F^+
    P_abs = abs(Pm);
    V_abs = abs(V_k);
    n_V = sum(V_k ~= 0, 1).' + size(V_k, 2);
    d_F = u(iF) - u0(iF);
    % the rows: a minimum-norm step, refined twice
    p = Pm * res;
    for r_c = 1:2
        u_r = u;
        if n_F, u_r(iF) = u_r(iF) + p; end
        p = p + Pm * (w - B * u_r);
    end
    % rows that the free set cannot meet in their own terms: one cell fixed
    % in them is released
    u_n = u;
    if n_F, u_n(iF) = u_n(iF) + p; end
    r_n = w - B * u_n;
    bad = abs(r_n) > erow_(B_abs, nnz_r, w, u_n, P);
    if any(bad)
        % their residual that the free set cannot remove (on the null space
        % of B_F') and the rows that share it
        q_r = r_n - U_k * (U_k.' * r_n);
        ii = ix_(bad | (abs(q_r) >= 1e-3 * max(abs(q_r(bad)))));
        % the cell whose move reduces it most and is allowed: an anchor in
        % either direction, a bound only inwards
        g_r = B(ii, :).' * q_r(ii);
        okv = any(big(ii, :), 1).' & (kink | (at_lb & g_r > 0) | ...
                                      (at_ub & g_r < 0));
        if ~any(okv), return; end                      % (overfixed)
        sc = okv .* abs(g_r) - ~okv;
        j = find(sc == max(sc), 1);
        if kink(j)
            s(j) = sign(g_r(j));
            kink(j) = false;
        elseif at_lb(j)
            s(j) = sign(lb(j) - u0(j));
            if s(j) == 0, s(j) = 1; end
            at_lb(j) = false;
        else
            s(j) = sign(ub(j) - u0(j));
            if s(j) == 0, s(j) = -1; end
            at_ub(j) = false;
        end
        free(j) = true;
        need(j) = true;
        continue;
    end
    % the null-space part from d_F; then two passes of refinement of the
    % rows and of the free conditions (by their residual after the fit of
    % lambda)
    if n_F
        p = p - (d_F - V_k * (V_k.' * d_F));
        for r_c = 1:2
            u_r = u;
            u_r(iF) = u_r(iF) + p;
            d_r = u_r(iF) - u0(iF);
            g = 2 * d_r;
            lam = -Pm.' * g;
            lam = lam - Pm.' * (g + B_F.' * lam);
            r_d = g + B_F.' * lam;
            ex = 4 * ep * (nnz_c(iF) + 2) .* (2 * abs(d_r) + ...
                 B_abs(:, iF).' * abs(lam));
            p = p + Pm * (w - B * u_r) - ...
                null_part_(r_d, ex, V_k, V_abs, n_V) / 2;
        end
    end
    [t_b, t_u] = tcell_(B_abs, big, nnz_r, w, u0, u, P);
    % rounding level of a step on a free cell: t_j, or B_F^+ applied to the
    % tolerances of the rows
    acc = t_u;
    own = 4 * ep * (abs(u) + abs(u0));
    if n_F
        acc(iF) = max(acc(iF), own(iF) + P_abs * erow_(B_abs, nnz_r, w, u, P));
    end
    if n_F && any(p ~= 0)
        [tau, j_b, kind] = ratio_test_(u, p, u0, lb, ub, s, free, 1, acc);
        u_t = u;
        u_t(iF) = u(iF) + tau * p;
        u(iF) = min(max(u_t(iF), lb(iF)), ub(iF));
        if j_b
            [u, at_lb, at_ub, kink, free] = move_(j_b, kind, u, lb, ub, ...
                u0, at_lb, at_ub, kink, free, t_u(j_b));
            continue;
        end
        % a full step: free cells on (or by noise across) a bound or their
        % anchor are fixed there; a cell released for the rows only if
        % across
        [t_b, t_u] = tcell_(B_abs, big, nnz_r, w, u0, u, P);
        t_b = t_b .* ~need;
        t_k = t_u .* ~need;
        l_lb = free & isfinite(lb) & (u_t - lb <= t_b);
        l_ub = free & isfinite(ub) & (ub - u_t <= t_b) & ~l_lb;
        l_k = free & ~(l_lb | l_ub) & (s .* (u_t - u0) <= t_k);
        if any(l_lb | l_ub | l_k)
            il = ix_(l_lb | l_ub | l_k);
            for jj = 1:numel(il)
                if l_lb(il(jj)), kd = 'lb';
                elseif l_ub(il(jj)), kd = 'ub';
                else, kd = 'kink'; end
                [u, at_lb, at_ub, kink, free] = move_(il(jj), kd, u, lb, ...
                    ub, u0, at_lb, at_ub, kink, free, t_u(il(jj)));
            end
            continue;
        end
        acc = t_u;
        own = 4 * ep * (abs(u) + abs(u0));
        acc(iF) = max(acc(iF), own(iF) + P_abs * erow_(B_abs, nnz_r, w, u, P));
    end
    % multipliers of the free conditions (consistent at a full step)
    d = u - u0;
    g_F = 2 * d(iF);
    if n_F, lam = -Pm.' * g_F; else, lam = zeros(m, 1); end
    for r_c = 1:2                                      % refinement, as above
        if n_F, lam = lam - Pm.' * (g_F + B_F.' * lam); end
    end
    % rounding level of each condition: of its own terms, of lambda (B_F^+'
    % applied to that of the free conditions) and 2*acc_j
    T_F = (nnz_c(iF) + 2) .* (2 * abs(d(iF)) + B_abs(:, iF).' * abs(lam));
    al = allow_(B_abs, nnz_c, d, lam, P_abs, T_F, acc);
    v = B.' * lam;
    e = viol_(v, d, at_lb, at_ub, kink, free) ./ al;
    if max([e(~free); 0]) > 1 && m
        % lambda is not unique: the null space of B_F' (with the cutoff of
        % B_F^+)
        if n_F && size(U_k, 2)
            [Qf, ~] = qr(U_k);
            N = Qf(:, (size(U_k, 2) + 1):m);
        else
            N = eye(m);
        end
        if size(N, 2)
            [okl, dl] = lp_abs_(B, N, v, d, at_lb, at_ub, kink);
            if okl
                % the free conditions refitted
                l2 = lam + dl;
                if n_F, l2 = l2 - Pm.' * (g_F + B_F.' * l2); end
                v2 = B.' * l2;
                e2 = viol_(v2, d, at_lb, at_ub, kink, free) ./ ...
                     allow_(B_abs, nnz_c, d, l2, P_abs, T_F, acc);
                % by the sum (as the LP); the free conditions must stay met
                if sum(e2) < sum(e) && ...
                        max([e2(free); 0]) <= max(1, max([e(free); 0]))
                    v = v2;                            %#ok<NASGU>
                    e = e2;
                end
            end
        end
    end
    if max([e; 0]) <= 1
        if any(abs(w - B * u) > erow_(B_abs, nnz_r, w, u, P))
            return;                                    % (rows)
        end
        u_out = u;
        ok = true;
        return;
    end
    % release the most violated bound or anchor condition
    nf = kink | at_lb | at_ub;
    e_nf = nf .* e - ~nf;
    if bland && any(e_nf > 1)
        j = find(e_nf > 1, 1);
    else
        j = find(e_nf == max(e_nf), 1);
    end
    if e_nf(j) <= 1, return; end                       % (free unmet)
    if kink(j)
        s(j) = -sign(v(j) + 2 * d(j));
        kink(j) = false;
    elseif at_lb(j)
        if abs(lb(j) - u0(j)) > t_u(j), s(j) = sign(lb(j) - u0(j));
        else, s(j) = 1; end
        at_lb(j) = false;
    else
        if abs(ub(j) - u0(j)) > t_u(j), s(j) = sign(ub(j) - u0(j));
        else, s(j) = -1; end
        at_ub(j) = false;
    end
    free(j) = true;
end
end                                                    % (limit)

function e = erow_(B_abs, nnz_r, w, v, P)
% rounding level of each row of B*v = w at v, 10*eps*(n_i + 1)*(|B|*|v| +
% |w|)_i + fl_i
e = 10 * eps * (nnz_r + 1) .* (B_abs * abs(v) + abs(w)) + p2_('flrow', P, v);
end

function [t_b, t_u] = tcell_(B_abs, big, nnz_r, w, u0, v, P)
% rounding level of each cell at v on a bound (of its value, t_b) and on
% its anchor (also of its anchor, t_u), plus the largest move that keeps
% each of its rows within its tolerance
if size(B_abs, 1)
    e = erow_(B_abs, nnz_r, w, v, P);
    R = e ./ (B_abs + ~big);
    R(~big) = Inf;
    rho = min(R, [], 1).';
    rho(isinf(rho)) = 0;
else
    rho = zeros(numel(v), 1);
end
t_b = 4 * eps * abs(v) + rho;
t_u = 4 * eps * (abs(v) + abs(u0)) + rho;
end

function q = null_part_(x, ex, V_k, V_abs, n_V)
% N*N'*x = x - V_k*V_k'*x with its entries at the rounding level of their
% terms (ex: that of x) set to 0
q = x - V_k * (V_k.' * x);
rnd = ex + V_abs * (V_abs.' * ex) + 2 * eps * (abs(x) + ...
      V_abs * (n_V .* (V_abs.' * abs(x))));
q = (abs(q) > rnd) .* q;
end

function e = viol_(v, d, at_lb, at_ub, kink, free)
% violation of each KKT condition (alpha = 1) in absolute (gradient) units,
% for v = B'*lambda: |2*d_j + v_j| for a free cell or on its anchor, the
% part of -(2*d_j + v_j) above 0 at a lower and of 2*d_j + v_j at an upper
% bound, 0 for lb = ub
g = 2 * d + v;
e = (free | kink) .* abs(g) + at_lb .* (g < 0) .* (-g) + at_ub .* (g > 0) .* g;
end

function a = allow_(B_abs, nnz_c, d, l, P_abs, T_F, acc)
% rounding level of each KKT condition at the multipliers l (at least the
% smallest float)
a = max(4 * eps * ((nnz_c + 2) .* (2 * abs(d) + B_abs.' * abs(l)) + ...
        B_abs.' * (P_abs.' * T_F)) + 2 * acc, realmin);
end

function [ok, dl] = lp_abs_(B, N, v, d, at_lb, at_ub, kink)
% shift lambda by N*t (N spans the null space of B_F', which leaves the
% free conditions unchanged) to minimize the sum of the violations of the
% anchor and bound conditions (alpha = 1). The large part of t is removed
% first by least squares on the centers of the conditions, and the
% conditions that the linear program leaves active are then met by least
% squares to the rounding level
ok = false; dl = [];
nf = kink | at_lb | at_ub;
if ~any(nf), return; end
G = B.' * N;
h = v + 2 * d;
t0 = lstsq_(G(nf, :), -h(nf));
r = h + G * t0;
Gm = [G(kink, :); -G(kink, :); -G(at_lb, :); G(at_ub, :)];
rhs = [-r(kink); r(kink); r(at_lb); -r(at_ub)];
q = size(N, 2);
K = numel(rhs);
% the sum of the violations, not their largest
[st, x] = lp_([zeros(q, 1); ones(K, 1)], [Gm, -eye(K)], rhs, q);
ok = true;
if st
    dl = N * t0;
    return;
end
t = x(1:q);
% the conditions at their limit (within the tolerance of the LP)
act = abs(Gm * t - rhs) <= 1e-9 * (abs(Gm) * abs(t) + abs(rhs));
if any(act)
    t_r = t + lstsq_(Gm(act, :), rhs(act) - Gm(act, :) * t);
    if sum(max(Gm * t_r - rhs, 0)) <= sum(max(Gm * t - rhs, 0)), t = t_r; end
end
dl = N * (t0 + t);
end

function x = lstsq_(A, b)
% minimum-norm least-squares solution (the cutoff max(m, n)*eps*sigma_max)
if isempty(A), x = zeros(size(A, 2), 1); return; end
[U, S, V] = svd(A, 'econ');
s = diag(S);
k = s > max(size(A)) * eps * max([s; 0]);
x = V(:, k) * ((U(:, k).' * b) ./ reshape(s(k), [], 1));
end

function [tau, j_b, kind] = ratio_test_(u, p, u0, lb, ub, s, free, lim, thr)
% largest step tau <= lim along p (on the free set) before a free u_j
% reaches a bound or its anchor; the blocking index and its kind (the
% first index, then a bound before the anchor); a component |p_j| <= thr_j
% (the rounding level of the step) does not block
idx = ix_(free);
tau = Inf;
j_b = 0;
kind = '';
kinds = {'lb', 'ub', 'kink'};
for k = 1:numel(idx)
    jj = idx(k);
    pk = p(k);
    if ~(pk ~= 0 && abs(pk) > thr(jj)), continue; end
    tt = Inf(3, 1);
    if pk < 0 && isfinite(lb(jj)), tt(1) = max(0, (lb(jj) - u(jj)) / pk); end
    if pk > 0 && isfinite(ub(jj)), tt(2) = max(0, (ub(jj) - u(jj)) / pk); end
    if s(jj) * pk < 0, tt(3) = max(0, (u0(jj) - u(jj)) / pk); end
    for i = 1:3
        if tt(i) < tau
            tau = tt(i);
            j_b = jj;
            kind = kinds{i};
        end
    end
end
if ~(tau < lim)
    j_b = 0;
    kind = '';
    tau = lim;
end
end

function [u, at_lb, at_ub, kink, free] = move_(j, kind, u, lb, ub, u0, ...
                                               at_lb, at_ub, kink, free, r)
% fix the free cell j on its constraint (lb, ub or its anchor, kink); an
% anchor within r of a bound goes on the bound
free(j) = false;
if strcmp(kind, 'kink') && abs(u0(j) - lb(j)) <= r
    kind = 'lb';
elseif strcmp(kind, 'kink') && abs(ub(j) - u0(j)) <= r
    kind = 'ub';
end
if strcmp(kind, 'lb')
    at_lb(j) = true;
    u(j) = lb(j);
elseif strcmp(kind, 'ub')
    at_ub(j) = true;
    u(j) = ub(j);
else
    kink(j) = true;
    u(j) = u0(j);
end
end
