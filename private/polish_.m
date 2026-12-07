function [ok, u_out] = polish_(A, U, w, u0, u, lb, ub, tol, tol_set, ...
                               tol_eq, tol_f, tol_row, P)
% POLISH_ Polish a Step 2 solution u (alpha = 1) on its active set. The
% components within tol_set (then sqrt(tol_set.*tol), then tol; one value
% per component) of a finite bound are fixed at it, and u0 is projected
% onto A*u = w on the free set (in the basis U of the range of A). The
% result is kept if its bound violation and the KKT sign violation are <=
% tol, ||A*u - w||_2 <= tol_eq (Inf = not checked), every row satisfies
% |A*u - w|_i <= tol_row*(|A|*|u| + |w|)_i + fl_i and its objective
% ||u - u0||_2^2 exceeds that of u by at most tol_f. A candidate that fails
% the check of the rows has the components it fixed in its unmet rows (not
% those with lb = ub, nor those whose entries there are rounding noise, <=
% n*eps*max|A|, n = max(m, n)) released and is projected again; then the
% components that cross a bound by more than tol are fixed again and those
% whose multipliers have the wrong sign are released, until an active set
% repeats (at most 21 sets of each detection). A candidate reached by a
% release is kept only if it meets the rows and the sign conditions at the
% rounding level (each row within 10*n*eps of its terms plus fl_i; each
% multiplier within 100*n*eps of its own terms plus the largest ones, its
% coefficients at the rounding noise ignored). If none is kept, of the
% first candidates that failed only the rows, the one with the smallest
% largest ratio of a row's error to its tolerance is returned, not as
% polished, if that ratio is smaller than for u. The sign conditions are
% found by the linear program min max(-mu/d) over the free equality
% multipliers (lp_).
u_s = u;
n = numel(u_s);
m = size(A, 1);
ep = eps;
f_max = sum((u_s - u0).^2) + tol_f;                    % not worse than u
e_r = 100 * max(m, n) * ep;                            % rounding levels of
e_c = 10 * max(m, n) * ep;                             % a multiplier, a row
A_abs = abs(A);
a_tiny = max(m, n) * ep * max([A_abs(:); 0]);
r_min = Inf;
u_min = [];
B = U.' * A;                                           % A in the U_k basis
ok = false;
for it_s = 1:3
    % the middle threshold separates e.g. a cell of 0 that a solver left at
    % 2*tolerance from a cell of 51 within tol_set of the bound 0
    if it_s == 1, tol_s = tol_set;
    elseif it_s == 2, tol_s = sqrt(tol_set .* tol);
    else, tol_s = tol; end
    at_lb = isfinite(lb) & (u_s - lb <= tol_s);
    at_ub = isfinite(ub) & (ub - u_s <= tol_s) & ~at_lb;
    seen = {};
    n_seen = 0;
    while n_seen <= min(2 * n, 20)                     % <= 21 sets
        key = sprintf('%d', [at_lb; at_ub]);
        if any(strcmp(seen, key)), break; end
        seen{end + 1} = key;                               %#ok<AGROW>
        n_seen = n_seen + 1;
        rel_c = n_seen > 1;                            % after a release
        % projection on F; a near-null direction of B_F can move u_F far
        % along it, so the objective is checked as well
        F = ~(at_lb | at_ub);                          % free set
        I = ~F & (lb < ub);                            % sign conditions
        u_p = u_s;
        u_p(at_lb) = lb(at_lb);
        u_p(at_ub) = ub(at_ub);
        iF = ix_(F); iN = ix_(~F);
        BF = B(:, iF);
        if ~isempty(BF)
            [U_F, S_F, V_F] = svd(BF, 'econ');
            s_F = diag(S_F);
        else
            U_F = zeros(size(B, 1), 0); s_F = zeros(0, 1);
            V_F = zeros(numel(iF), 0);
        end
        kk = s_F > max(size(BF)) * ep * max([s_F; 0]); % cutoff of pinv
        P_inv = (V_F(:, kk) ./ reshape(s_F(kk), 1, [])) * U_F(:, kk).';
        if ~isempty(iF)
            if isempty(iN), r_N = w; else, r_N = w - A(:, iN) * u_p(iN); end
            u_p(iF) = u0(iF) + P_inv * (U.' * r_N - BF * u0(iF));
        end
        lo = F & (u_p < lb - tol);                     % bound violated
        hi = F & (u_p > ub + tol) & ~lo;
        if rel_c && any(lo | hi)                       % fixed again
            at_lb = at_lb | lo;
            at_ub = at_ub | hi;
            continue;
        end
        u_c = min(max(u_p, lb), ub);                   % verify the clipped
        if any(lo | hi) || sum((u_c - u0).^2) > f_max, break; end
        e_ok = isinf(tol_eq) || norm(A * u_c - w) <= tol_eq;
        % bound multipliers mu = h - G*t >= 0 (t: free equality multipliers)
        % within tol, after a release within the rounding level of their
        % terms |u - u0| + |B|'*|y|
        if ~isempty(iF), y = P_inv.' * (u_p(iF) - u0(iF));
        else, y = zeros(size(B, 1), 1); end
        N = null_(U_F(:, kk).');                       % B_F'*N = 0
        iI = ix_(I);
        n_I = numel(iI);
        sg = 2 * double(at_lb(iI)) - 1;
        hv = u_p - u0 - B.' * y;
        h = sg .* hv(iI);
        G = sg .* (B(:, iI).' * N);
        if rel_c                                       % rounding noise of G
            G = G .* (abs(G) > e_r * (abs(B(:, iI)).' * abs(N)));
        end
        q = size(N, 2);
        t = zeros(q, 1);
        dd = abs(u_p - u0) + abs(B).' * abs(y);
        dd = dd(iI);
        if rel_c, dd = e_r * (dd + max([dd; 0])); else, dd = tol(iI); end
        % min max(-mu/d); a first candidate first unscaled
        for c_try = (1 + rel_c):2
            if ~(n_I && q && any(h - G * t < -dd)), break; end
            if c_try == 1, c_d = ones(n_I, 1); else, c_d = dd; end
            [st, x_lp] = lp_([zeros(q, 1); 1], [G ./ c_d, -ones(n_I, 1)], ...
                             h ./ c_d, q);
            if ~st, t = x_lp(1:q); end
        end
        mu = h - G * t;
        if ~rel_c && any(mu < -dd), break; end         % wrong signs
        % rows within tol_row (first candidate) or the rounding level
        if rel_c, c_r = e_c; else, c_r = tol_row; end
        r_i = abs(A * u_c - w) ./ max(c_r * (A_abs * abs(u_c) + abs(w)) + ...
                                      p2_('flrow', P, u_c), realmin);
        mx = max([r_i; 0]);
        if e_ok && mx <= 1 && (~n_I || all(mu >= -dd))
            u_out = u_c;
            ok = true;
            return;
        end
        if ~rel_c && e_ok && mx < r_min
            u_min = u_c;
            r_min = mx;
        end
        % a component fixed here, not by lb = ub, that an unmet row needs is
        % released, after a release also one with a wrong sign
        rel = any((A_abs > a_tiny) & (r_i > 1), 1).';
        if n_I, rel(iI) = rel(iI) | (mu < -dd); end
        rel = rel & I;
        if ~any(rel), break; end
        at_lb = at_lb & ~rel;
        at_ub = at_ub & ~rel;
    end
end
% no first candidate meets every row: the one closest to them, if it is
% closer than u, not as polished
u_out = u_s;
if ~isempty(u_min)
    r_i = abs(A * u_s - w) ./ max(tol_row * (A_abs * abs(u_s) + abs(w)) + ...
                                  p2_('flrow', P, u_s), realmin);
    if r_min < max([r_i; 0])
        u_out = u_min;
    end
end
end

function N = null_(X)
% orthonormal basis of the null space of X (the cutoff max(m, n)*eps*
% sigma_max), the identity for an X with no rows
if ~size(X, 1), N = eye(size(X, 2)); return; end
if ~size(X, 2), N = zeros(0, 0); return; end
[~, ~, V] = svd(X);
s = svd(X);                                            % (diag of a 1 x n S
                                                       % is a matrix)
k = sum(s > max(size(X)) * eps * max([s; 0]));
N = V(:, (k + 1):end);
end
