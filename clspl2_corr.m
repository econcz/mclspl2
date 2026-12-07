function [res, model] = clspl2_corr(model, varargin)
%CLSPL2_CORR Structural correlogram of the CLSP constraint part.
%
%   Syntax:
%
%     [res, model] = clspl2_corr(model)
%     [res, model] = clspl2_corr(model, 'reset', false, 'threshold', 0)
%
%   Description:
%
%   clspl2_corr computes the structural correlogram of the constraint part
%   of a fitted CLSP model: a row-deletion sensitivity analysis of the
%   canonical constraint rows C_canon = [C S 0], which evaluates the
%   marginal effect of each constraint row on numerical stability, angular
%   alignment and the estimate.
%
%   Options:
%
%     'reset' : logical, default = false
%       If true, recomputes the values stored in the model (they are reused
%       otherwise, unless the model was refitted).
%
%     'threshold' : numeric, default = 0
%       A finite number: only the rows with RMSA_i >= threshold are
%       returned; the default keeps every row with a defined RMSA_i (none
%       for k < 2).
%
%   Details:
%
%   For each row i of C_canon (c_i), RMSA_i = sqrt(1/(k - 1)*sum_{j~=i}
%   cos^2(c_i, c_j)), and the total RMSA = sqrt(2/(k(k - 1))*sum_{i<j}
%   cos^2(c_i, c_j)) (NaN for k < 2). Row i is deleted, and the model is
%   refitted with the fitted settings (final, alpha, r, rcond, Z,
%   tolerance, iteration_limit, cond_tolerance, bounds, slack_sign, scale),
%   i.e. k refits for k constraint rows (a single row leaves a refit
%   without constraint rows); the changes of kappaC, kappaB, kappaA, nrmse
%   and of the norms of zhat, z and x (range-safe) are reported. The
%   warnings of the refits are silenced; the refits whose Step 1 did not
%   converge (step1 neither 'converged' nor 'bvls fallback') or whose Step
%   2 fell back to zhat are counted and reported by one summary warning,
%   'corr(): N of k refits failed (<reasons>)' (mclspl2:warn); their values
%   are still included.
%
%   Returns:
%
%   res - a struct: constraint (1-based indices), rmsa_i, rmsa_dkappaC,
%     rmsa_dkappaB, rmsa_dkappaA, rmsa_dnrmse, rmsa_dzhat, rmsa_dz, rmsa_dx
%     (per-row values; rmsa_dx of ||x||_F for a matrix x), rmsa (total
%     RMSA) and failures (number of failed refits)
%   model - the model with these values stored (MATLAB structs are values:
%     keep the second output to keep them)
%
%   Errors (mclspl2:input):
%
%   'corr() requires a fitted model.', 'reset must be true or false, got
%   ....', 'threshold must be a finite number.' and the option errors
%   ('clspl2_corr: unknown option ...').
%
%   Limitations:
%
%   The RMSA and the correlogram describe the geometry of the constraint
%   rows and the effect of deleting them, not statistical significance;
%   the k refits can be slow.
%
%   References:
%
%   Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
%   Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
%   Mathematics, 13(21), 3476. https://doi.org/10.3390/math13213476
%
%   Examples:
%
%     % AP (TM) 3 x 3 with known totals and five noisy known cells, x >= 0
%     X = [2 1 1; 0 3 2; 1 2 3]; Xt = X'; cells = [1 3 5 7 9]; I = eye(9);
%     b = [sum(X, 2); sum(X, 1)'; Xt(cells)' + [0.2; -0.1; 0.1; 0; -0.2]];
%     model = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'M', I(cells, :), ...
%                    'b', b, 'bounds', [0 Inf]);
%     [res, model] = clspl2_corr(model);    % one refit per constraint row
%     fprintf('%.4f ', res.rmsa_i); fprintf('| rmsa %.4f\n', res.rmsa)
%     res = clspl2_corr(model, 'threshold', 0.5);   % stored values reused
%
%   See also CLSPL2, CLSPL2_TTEST, CLSPL2_SUMMARY.
o = opts_(struct('reset', false, 'threshold', 0), varargin, 'clspl2_corr');
helpers_('fitted', model, 'corr');
helpers_('flag', o.reset, 'reset');
if ~(isnumeric(o.threshold) && isscalar(o.threshold) && ...
        isreal(o.threshold) && isfinite(o.threshold))
    error('mclspl2:input', 'threshold must be a finite number.');
end
k = model.C_idx(1); p = model.C_idx(2);
nrm2 = @(v) helpers_('norm2', v);                      % range-safe norms
C = model.A(1:k, :);
nrm = helpers_('colnorm', C.');                        % range-safe
G = (C ./ nrm) * (C ./ nrm).';                         % cosines of the rows
% (RMSA) Total RMSA (no pair of rows: NaN)
if isempty(model.rmsa) || o.reset
    if k < 2
        model.rmsa = NaN;
    else
        model.rmsa = sqrt(sum(G(triu(true(k), 1)).^2) * 2 / k / (k - 1));
    end
end
% (RMSA) Constraint-wise RMSA, changes in condition numbers and GoF
if numel(model.rmsa_i) ~= k || o.reset
    f = {'rmsa_i', 'rmsa_dkappaC', 'rmsa_dkappaB', 'rmsa_dkappaA', ...
         'rmsa_dnrmse', 'rmsa_dzhat', 'rmsa_dz', 'rmsa_dx'};
    for q = 1:numel(f), model.(f{q}) = NaN(k, 1); end
    fails = {};
    tmp = model;
    for i = 1:k
        keep = setdiff(1:size(model.A_base, 1), i);
        tmp.A_base = model.A_base(keep, :);
        tmp.b = model.b(keep);
        tmp.C_idx = [k - 1, p];
        [tmp, fail] = refit_(tmp, model);
        if ~isempty(fail), fails{end + 1} = fail; end  %#ok<AGROW>
        if k >= 2
            g = G(i, :); g(i) = [];
            model.rmsa_i(i) = sqrt(sum(g.^2) / (k - 1));
        end
        model.rmsa_dkappaC(i) = tmp.kappaC - model.kappaC;
        model.rmsa_dkappaB(i) = tmp.kappaB - model.kappaB;
        model.rmsa_dkappaA(i) = tmp.kappaA - model.kappaA;
        model.rmsa_dnrmse(i)  = tmp.nrmse  - model.nrmse;
        model.rmsa_dzhat(i)   = nrm2(tmp.zhat) - nrm2(model.zhat);
        model.rmsa_dz(i)      = nrm2(tmp.z)    - nrm2(model.z);
        model.rmsa_dx(i)      = nrm2(tmp.x)    - nrm2(model.x);
    end
    model.rmsa_failures = numel(fails);
    if ~isempty(fails)
        warning('mclspl2:warn', 'corr(): %d of %d refits failed (%s)', ...
                numel(fails), k, strjoin(unique(fails), '; '));
    end
end
% Return the correlogram
idx = find(model.rmsa_i >= o.threshold);
res = struct('constraint', idx, 'rmsa_i', model.rmsa_i(idx), ...
             'rmsa_dkappaC', model.rmsa_dkappaC(idx), ...
             'rmsa_dkappaB', model.rmsa_dkappaB(idx), ...
             'rmsa_dkappaA', model.rmsa_dkappaA(idx), ...
             'rmsa_dnrmse', model.rmsa_dnrmse(idx), ...
             'rmsa_dzhat', model.rmsa_dzhat(idx), ...
             'rmsa_dz', model.rmsa_dz(idx), 'rmsa_dx', model.rmsa_dx(idx), ...
             'rmsa', model.rmsa, 'failures', model.rmsa_failures);
end
