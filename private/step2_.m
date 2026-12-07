function [u, ok, reason, status] = step2_(B, u0, lb, ub, u_h, s_d, P)
% STEP2_ min ||u - u0||_2^2 s.t. B*u = 0, lb <= u <= ub, where B (V_k') has
% orthonormal rows and u = 0 is feasible: the correction y = (z - u_h)/s_d
% of Step 2 from the bounded Step 1 fit u_h (which meets every row of
% A_k*z = w*; P is the retained system, see p2_). The program is solved
% by a semismooth Newton method on its dual: for the multipliers
% lambda, u(lambda) = clip(u0 - B'*lambda, lb, ub) satisfies the bounds, and
% the dual function is concave with the gradient F(lambda) = B*u(lambda).
% The minimizer is unique, so F(lambda) = 0 gives the solution.
% - Direction: the regularized Newton step (B_F*B_F' + mu*I)^-1*F on the
%   free set, mu = min(1, ||F||/s_0), s_0 = max(1, ||u0||_inf); a singular
%   B_F*B_F' (e.g. a solution on the bounds) still gives a direction, and
%   mu -> 0 near the solution.
% - Step: first the maximizer of the piecewise quadratic dual along the
%   direction found by exact_step_ (a flat segment is crossed to its
%   breakpoint; exact on the pieces between the breakpoints it keeps, t = 1
%   if it finds none), halved until it passes an Armijo test or a rounding
%   guard, at most to 1e-10 of the first trial and while lambda still
%   changes; the gradient direction is the fallback, and without an
%   accepted step the iterations stop.
% - Face solve (face_): near the solution (||F|| <= 1e-6*s_0) and if lambda
%   stalls, the program is solved in the primal on the face of lambda:
%   u_F = B_F^+*r + N*N'*u0_F, r = -B_A*u_A, N a basis of null(B_F); it is
%   the solution if it meets the rows and the KKT conditions of the face;
%   after a stall, it is also kept if it is closer to convergence.
% - Exit: converged ('optimal') at ||F|| <= 1e-12 (in the units of the
%   correction) if every row of A_k*z = w* at z = u_h + s_d*u is met within
%   1e-12 times its own terms plus its floor fl_i and the rounding of the
%   dual's own computation, 10*n*eps*s_d*(|A_k|*(|u| + |u0| + |B'*lambda|))_i
%   (rr_); an exit at ||F|| <= 1e-6 is left to the verification of the
%   caller ('optimal_inaccurate').
% - A non-finite u0 or B fails at once.
ok = true; reason = ''; status = 'optimal';
if ~all(isfinite(u0)) || ~all(isfinite(B(:)))
    u = zeros(size(u0)); ok = false;
    reason = 'non-finite input (u0 or B)';
    return;
end
lam = zeros(size(B, 1), 1);
tolF = 1e-12;
s_0 = max([1; abs(u0)]);
if size(B, 1) == 0                                     % A_k = 0: clip(u0)
    u = min(max(u0, lb), ub);
    return;
end
for it = 1:1000
    v = u0 - B.' * lam;
    u = min(max(v, lb), ub);
    F = B * u;
    nF = norm(F);
    a = abs(u) + abs(u0) + abs(B.' * lam);
    if nF <= tolF && rr_(P, u, a, u_h, s_d) <= 1       % and every row
        return;
    end
    % near the solution, the primal on the face of lambda: a degenerate
    % bound (at the solution with a zero multiplier) makes B_F*B_F'
    % singular, and the Newton step along it ran lambda to 1e10, where the
    % dual is lost in rounding
    if nF <= 1e-6 * s_0
        [kf, u1] = face_(B, u0, lb, ub, v, u);
        if kf && norm(B * u1) <= tolF && rr_(P, u1, a, u_h, s_d) <= 1
            u = u1;
            return;
        end
    end
    g0 = 0.5 * (u - u0).' * (u - u0) + lam.' * F;
    iF = ix_((v > lb) & (v < ub));                    % free coordinates
    acc = false;
    for newton = [1, 0]
        if newton                                      % regularized Newton
            mu = min(1, nF / s_0);                     % (the eigenvalues of
            if ~isempty(iF)                            % B_F*B_F' are <= 1)
                BF = B(:, iF);
                Hm = BF * BF.';
                Hm = (Hm + Hm.') / 2;
                [X, L] = eig(Hm);
                L = diag(L);
                L = L .* (L > 0);
                d = (X ./ (L + mu).') * (X.' * F);
            else
                d = F;
            end
        else
            d = F;                                     % gradient ascent
        end
        slope = F.' * d;
        t = exact_step_(v, B.' * d, lb, ub, slope);
        if ~(t > 0 && t < realmax), t = 1; end         % else a unit step
        t_min = 1e-10 * min(1, t);
        while t >= t_min
            lam1 = lam + t * d;
            if isequal(lam1, lam), break; end          % below its rounding
            u1 = min(max(u0 - B.' * lam1, lb), ub);
            F1 = B * u1;
            nF1 = norm(F1);
            g1 = 0.5 * (u1 - u0).' * (u1 - u0) + lam1.' * F1;
            % Armijo ascent, or (a rounding guard) a smaller ||F|| with g
            % lower by no more than its rounding level
            if isfinite(g1) && (g1 >= g0 + 1e-4 * min(1, t) * slope || ...
                    (g1 >= g0 - 1e-13 * max(1, abs(g0)) && nF1 < nF))
                acc = true;
                break;
            end
            t = t / 2;
        end
        if acc, break; end
    end
    if ~acc, break; end
    lam = lam1;
end
v = u0 - B.' * lam;
u = min(max(v, lb), ub);
F = B * u;
a = abs(u) + abs(u0) + abs(B.' * lam);
% primal, on the face: optimal if its KKT conditions hold, else kept if it
% is closer to convergence
if ~(norm(F) <= tolF && rr_(P, u, a, u_h, s_d) <= 1)
    [kf, u1] = face_(B, u0, lb, ub, v, u);
    if ~isempty(u1)
        F1 = B * u1;
        r1 = rr_(P, u1, a, u_h, s_d);
        r0 = rr_(P, u, a, u_h, s_d);
        if (kf && norm(F1) <= tolF && r1 <= 1) || ...
                max(norm(F1) / tolF, r1) < max(norm(F) / tolF, r0)
            u = u1;
            F = F1;
        end
    end
end
if norm(F) <= tolF && rr_(P, u, a, u_h, s_d) <= 1
    return;
end
if norm(F) <= 1e-6                                     % verified by caller
    status = 'optimal_inaccurate';
    return;
end
ok = false;
status = '';
reason = sprintf('dual Newton did not converge (||V_k''*y||_2 = %s)', ...
                 helpers_('fmt', norm(F)));
end

function [ok, u1] = face_(B, u0, lb, ub, v, u)
% the program in the primal on the face of lambda (the closed free set F of
% v = u0 - B'*lambda; the others at the bound that clips them): u1_F =
% B_F^+*r + N*N'*u0_F, r = -B_A*u_A, N a basis of null(B_F), and whether
% u1 satisfies the KKT conditions of the face (u1_F within its bounds, and
% the bound multipliers of the right sign within 1e-9 of their terms)
ok = false;
u1 = zeros(0, 1);
fr = (v >= lb) & (v <= ub) & (lb < ub);                % free (closed)
iF = ix_(fr); iA = ix_(~fr);
if isempty(iF), return; end
BF = B(:, iF);
if isempty(iA), r = zeros(size(B, 1), 1); else, r = -B(:, iA) * u(iA); end
[~, ~, V] = svd(BF);
s = svd(BF);
k = sum(s > max(size(BF)) * eps * max([s; 0]));
Pi = helpers_('pinv', BF);
u1 = u;
u1(iF) = Pi * r;
if k < numel(iF)                                       % null(B_F)
    N = V(:, (k + 1):end);
    u1(iF) = u1(iF) + N * (N.' * u0(iF));
end
ok = all(u1(iF) >= lb(iF)) && all(u1(iF) <= ub(iF));
u1 = min(max(u1, lb), ub);
if ~ok || isempty(iA), return; end
g = u1 - u0;
lam = -Pi.' * g(iF);
mu = g(iA) + B(:, iA).' * lam;
tm = 1e-9 * (abs(g(iA)) + abs(B(:, iA)).' * abs(lam)) + ...
     1e-15 * max([1; abs(u0)]);
sg = double(v(iA) < lb(iA)) - double((v(iA) > ub(iA)) & (lb(iA) < ub(iA)));
ok = all(sg .* mu >= -tm);
end

function r = rr_(P, u, a, u_h, s_d)
% largest ratio of the error of a row of A_k*z = w*, z = u_h + s_d*u, to
% 1e-12 times its terms plus its floor fl_i and the rounding of the dual
% Newton's computation, 10*n*eps*s_d*(|A_k|*a)_i (<= 1: met)
if isempty(P.A), r = 0; return; end
z = u_h + s_d * u;
t = 1e-12 * (P.Aa * abs(z) + abs(P.w)) + p2_('flrow', P, z) + ...
    10 * max(size(P.A)) * eps * s_d * (P.Aa * a);
r = max([abs(P.A * z - P.w) ./ max(t, realmin); 0]);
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
% (Inf: none found); breakpoints of components of w within the rounding
% of the product are dropped as well (see mv below), so that a genuine
% nearby breakpoint of such a component can be missed
t = Inf;
if ~(p > 0 && isfinite(p)), return; end
mw = max(abs(w));
if ~(mw > 0 && isfinite(mw)), return; end
t_cap = 1e300 / mw;                                    % |t*w| <= 1e300
if ~(t_cap < realmax), t_cap = realmax; end
u_c = min(max(v, lb), ub);
% movable; a component of w = B'*d within the rounding of the product
% (B has orthonormal rows: about eps*||d|| = eps*||w||) has no meaningful
% breakpoint: crossing one at t ~ 1e15 (GNU Octave's LAPACK, a feasible
% set of one point, two equal columns of B rounded 3e-16 apart) ran
% lambda to 1e15 and dual Newton into a stall
mv = abs(w) > 8 * eps * norm(w) & lb < ub;
il = mv & isfinite(lb); iu = mv & isfinite(ub);
T = [(v(il) - lb(il)) ./ w(il); (v(iu) - ub(iu)) ./ w(iu)];
T = unique(T(T > 0 & T <= t_cap));                     % sorted, ties merged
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
