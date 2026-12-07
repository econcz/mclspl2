function [res, model] = clspl2_ttest(model, varargin)
%CLSPL2_TTEST Bootstrap or Monte Carlo t-test of the NRMSE.
%
%   Syntax:
%
%     [res, model] = clspl2_ttest(model)
%     [res, model] = clspl2_ttest(model, 'sample_size', 50, 'seed', [], ...
%                                 'distribution', 'normal', ...
%                                 'partial', false, 'simulate', false, ...
%                                 'reset', false)
%
%   Description:
%
%   clspl2_ttest builds a sample of NRMSE values under H0 and runs a
%   one-sample t-test of whether the mean of the sample equals the observed
%   NRMSE. The sample is drawn either by a nonparametric bootstrap of the
%   fitted residuals (the default) or by simulation: synthetic right-hand
%   sides are drawn from a given distribution, and the model is refitted
%   with the fitted settings.
%
%   Options:
%
%     'sample_size' : integer, default = 50
%       Size B of the sample under H0, a whole number from 2 to 2^31 - 1.
%
%     'seed' : integer or [], default = [] (the stored seed, 123456789)
%       Seed of MATLAB's rng (an integer in [0, 2^32 - 1]), stored in the
%       model; the generator is seeded for every call and its previous
%       state is restored afterward, also after an error.
%
%     'distribution' : char, default = 'normal'
%       Used only if 'simulate' is true: 'normal' (standard), 'uniform' (on
%       (-1, 1)) or 'laplace' (scale 1).
%
%     'partial' : logical, default = false
%       If true, the test uses the NRMSE of the M rows: the simulation
%       keeps b_C and draws b_M, and the bootstrap resamples e_M = b_M -
%       M*x. Without M rows, a warning is issued and the full NRMSE is used.
%
%     'simulate' : logical, default = false
%       If true, Monte Carlo simulation instead of the bootstrap.
%
%     'reset' : logical, default = false
%       Accepted for API parity only: the sample is recomputed on every
%       call (the same seed gives the same sample).
%
%   Details:
%
%   t = (nrmse - mean_null)/(std_null/sqrt(B)), df = B - 1. The bootstrap
%   resamples the fitted residuals with replacement; their expected sum of
%   squares equals the observed one, so the null mean is close to the
%   observed NRMSE by construction and the test checks the resampling
%   variability, not the goodness of fit. The simulation tests whether the
%   observed NRMSE equals the mean NRMSE of a pure-noise right-hand side;
%   its refits are silenced, and those that failed (Step 1 not converged
%   or a Step 2 fallback) are counted and reported by one warning,
%   'ttest(): N of B refits failed (<reasons>)'. The denominator is the
%   Monte Carlo standard error, which shrinks as B grows: the p-values are
%   descriptive. The tails of Student's t are computed by betainc (base
%   MATLAB), each directly.
%
%   Returns:
%
%   res - a struct: p_one_left (the left tail P(T <= t), T ~ t(B - 1)),
%     p_one_right (the right tail P(T >= t), computed directly, so that it
%     is small but positive for a large t), p_two_sided (2*P(T >= |t|)),
%     nrmse (the observed value), mean_null, std_null and failures (number
%     of failed refits, 0 for the bootstrap)
%   model - the model with the sample stored in nrmse_ttest
%
%   Warnings (mclspl2:warn):
%
%   'No M-block present in A; falling back to full NRMSE t-test.'
%   'The NRMSE is not finite (sd(b) = 0); p-values are undefined (nan).' -
%     the observed NRMSE or a value of the null sample is Inf; the p-values
%     are NaN (mean_null and std_null too for a non-finite sample).
%   'The null NRMSE sample has zero variance; p-values are undefined
%     (nan).'
%   'ttest(): N of B refits failed (<reasons>)'
%
%   Errors (mclspl2:input):
%
%   'ttest() requires a fitted model.', 'sample_size must be an integer >=
%   2, got ....', 'seed must be empty or an integer in [0, 2^32 - 1], got
%   ....', 'Unsupported distribution: ....', 'partial must be true or
%   false, got ....' (likewise simulate, reset) and the option errors.
%
%   Limitations:
%
%   The test is heuristic: it compares the observed value with the mean of
%   the sample, not with its spread, and any nonzero difference becomes
%   significant with enough draws. The samples differ from those of rclsp
%   and pyclsp (other random number generators).
%
%   Examples:
%
%     % AP (TM) 3 x 3 with known totals and five noisy known cells, x >= 0
%     X = [2 1 1; 0 3 2; 1 2 3]; Xt = X'; cells = [1 3 5 7 9]; I = eye(9);
%     b = [sum(X, 2); sum(X, 1)'; Xt(cells)' + [0.2; -0.1; 0.1; 0; -0.2]];
%     model = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'M', I(cells, :), ...
%                    'b', b, 'bounds', [0 Inf]);
%     res = clspl2_ttest(model, 'sample_size', 30, 'seed', 1, ...
%                        'partial', true);
%     fprintf('%.4f %.4f %.4g\n', res.nrmse, res.mean_null, res.p_two_sided)
%     res = clspl2_ttest(model, 'sample_size', 20, 'simulate', true);
%
%   See also CLSPL2, CLSPL2_CORR, CLSPL2_SUMMARY.
o = opts_(struct('sample_size', 50, 'seed', [], 'distribution', 'normal', ...
                 'partial', false, 'simulate', false, 'reset', false), ...
          varargin, 'clspl2_ttest');
helpers_('fitted', model, 'ttest');
n_s = o.sample_size;
if ~(isnumeric(n_s) && isscalar(n_s) && isreal(n_s) && isfinite(n_s) && ...
        n_s >= 2 && n_s <= 2^31 - 1 && n_s == round(n_s))   % as pyclsp
    error('mclspl2:input', 'sample_size must be an integer >= 2, got %s.', ...
          helpers_('show', n_s));
end
if ~isempty(o.seed)
    helpers_('seed', o.seed);
    model.seed = o.seed;
end
for f = {'partial', 'simulate', 'reset'}
    helpers_('flag', o.(f{1}), f{1});
end
if ~(ischar(o.distribution) && size(o.distribution, 1) <= 1)
    error('mclspl2:input', 'Unsupported distribution: %s.', ...
          helpers_('show', o.distribution));
end
switch lower(o.distribution)
    case 'normal',  dist = @(n) randn(n, 1);
    case 'uniform', dist = @(n) 2 * rand(n, 1) - 1;
    case 'laplace', dist = @(n) log(rand(n, 1)) - log(rand(n, 1));
    otherwise
        error('mclspl2:input', 'Unsupported distribution: %s.', o.distribution);
end
k = model.C_idx(1); n = model.C_idx(2);
partial = logical(o.partial);
if partial && size(model.A, 1) == k
    warning('mclspl2:warn', ...
            ['No M-block present in A; falling back to full ' ...
             'NRMSE t-test.']);
    partial = false;
end
state = rng;                                           % restored afterward,
restore = onCleanup(@() rng(state));                   %#ok<NASGU> also on error
rng(model.seed);
rows = (k + 1):numel(model.b);
model.nrmse_ttest = NaN(n_s, 1);
fails = {};
if ~o.simulate                                         % bootstrap
    if ~partial
        r_all = model.A * model.z - model.b;
        b = model.b;
    else
        r_all = model.b(rows) - model.A(rows, 1:n) * model.z(1:n);
        b = model.b(rows);
    end
    for q = 1:n_s
        boot = r_all(randi(numel(r_all), numel(r_all), 1));
        model.nrmse_ttest(q) = helpers_('nrmse', boot, b);
    end
else                                                   % Monte Carlo
    tmp = model;
    for q = 1:n_s
        if ~partial
            tmp.b = dist(numel(model.b));
        else
            tmp.b = [model.b(1:k); dist(numel(rows))];
        end
        [tmp, fail] = refit_(tmp, model);
        if ~partial
            model.nrmse_ttest(q) = tmp.nrmse;
        else
            model.nrmse_ttest(q) = tmp.nrmse_partial;
        end
        if ~isempty(fail), fails{end + 1} = fail; end  %#ok<AGROW>
    end
end
model.nrmse_ttest_failures = numel(fails);
if ~isempty(fails)
    warning('mclspl2:warn', 'ttest(): %d of %d refits failed (%s)', ...
            numel(fails), n_s, strjoin(unique(fails), '; '));
end
% Return the t-test (NaN p-values if undefined)
if ~partial, nrmse = model.nrmse; else, nrmse = model.nrmse_partial; end
s = model.nrmse_ttest;
fin = all(isfinite(s));
if fin, mean_null = mean(s); std_null = std(s);
else, mean_null = NaN; std_null = NaN; end
if ~(fin && isfinite(nrmse))
    warning('mclspl2:warn', ...
            ['The NRMSE is not finite (sd(b) = 0); p-values ' ...
             'are undefined (nan).']);
    p_left = NaN; p_right = NaN; p_two = NaN;
elseif std_null > 0
    t = (nrmse - mean_null) / (std_null / sqrt(n_s));
    p_left = ttail_(-t, n_s - 1);                      % P(T <= t)
    p_right = ttail_(t, n_s - 1);                      % not 1 - p_left
    p_two = 2 * ttail_(abs(t), n_s - 1);
else
    warning('mclspl2:warn', ['The null NRMSE sample has zero variance; ' ...
            'p-values are undefined (nan).']);
    p_left = NaN; p_right = NaN; p_two = NaN;
end
res = struct('p_one_left', p_left, 'p_one_right', p_right, ...
             'p_two_sided', p_two, 'nrmse', nrmse, 'mean_null', mean_null, ...
             'std_null', std_null, 'failures', model.nrmse_ttest_failures);
end

function p = ttail_(t, df)
% upper tail P(T >= t) of Student's t with df degrees of freedom, computed
% directly by the regularized incomplete beta function (base MATLAB), so
% that a large t gives its small tail (1 - P(T <= t) was 0 for t = 12.9
% with df = 1999 instead of 6.2e-37)
tail = 0.5 * betainc(df / (df + t^2), df / 2, 0.5);
if t >= 0, p = tail; else, p = 1 - tail; end
end
% an extra line to even the total number
