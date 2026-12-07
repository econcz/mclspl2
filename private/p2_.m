function r = p2_(name, P, u, c)
% P2_ Checks of a point u of Step 2 on the retained system P (A_k, |A_k|,
% U_k, w*, the floors) in the units of u:
%   p2_('flrow', P, u)     absolute floor fl_i of the tolerance of each row
%                          of A_k*u = w*: the rounding of its unknowns,
%                          10*eps*(|A_k|*sigma)_i, plus the noise of a
%                          truncated A_k (singular values discarded),
%                          30*eps*(|U_k|*S_k*|V_k|'*|u|)_i
%   p2_('esol', P, u)      error of u in the units of u, ||A_k^+*(A_k*u -
%                          w*)||_2 = ||S_k^-1*U_k'*(A_k*u - w*)||_2
%   p2_('rrow', P, u, c)   largest ratio of the error of a row to its
%                          tolerance c*(|A_k|*|u| + |w*|)_i + fl_i (<= 1:
%                          every row met in its own terms)
%   p2_('rowratio', P, u)  the same with the rounding level 10*eps*(n_i +
%                          1)*(|A_k|*|u| + |w*|)_i + fl_i (n_i: the entries
%                          of row i above the noise, max(m, n)*eps*max|A_k|)
switch name
    case 'flrow'
        r = P.fl_rnd;
        if P.trunc
            r = r + 30 * eps * (P.Ua * (P.sk .* (P.Va.' * abs(u))));
        end
    case 'esol'
        if isempty(P.sk), r = 0; return; end
        r = norm((P.U.' * (P.A * u - P.w)) ./ P.sk);
    case 'rrow'
        if isempty(P.A), r = 0; return; end
        t = c * (P.Aa * abs(u) + abs(P.w)) + p2_('flrow', P, u);
        r = max([abs(P.A * u - P.w) ./ max(t, realmin); 0]);
    case 'rowratio'
        if isempty(P.A), r = 0; return; end
        nnz_r = sum(P.Aa > max(size(P.Aa)) * eps * max(P.Aa(:)), 2);
        t = 10 * eps * (nnz_r + 1) .* (P.Aa * abs(u) + abs(P.w)) + ...
            p2_('flrow', P, u);
        r = max([abs(P.A * u - P.w) ./ max(t, realmin); 0]);
    otherwise
        error('mclspl2:internal', 'unknown check %s', name);
end
end
