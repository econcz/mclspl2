function model = clspl2_solve(model, varargin)
%CLSPL2_SOLVE Refit a CLSP model.
%
%   Syntax:
%
%     model = clspl2_solve(model, 'Name', Value, ...)
%
%   Description:
%
%   clspl2_solve refits a model returned by clspl2 with the options of
%   clspl2 (see help clspl2): the estimator, its tolerances, statuses,
%   warnings and errors are those of clspl2.
%
%   Details:
%
%   Without 'C', 'M' and ('m', 'p'), the stored specification (A_base, i.e.
%   A without Q) is reused, with a new 'b' if given (one entry per row of
%   A_base); with any of them, a new specification is built. The settings
%   final, rcond, tolerance, iteration_limit, Z, bounds, slack_sign and
%   scale keep their stored values if not given; r and cond_tolerance return
%   to their defaults (1 and 1e-14). Q is appended anew by every fit, so a
%   fit with r = 1 after one with r = 3 equals a fresh fit with r = 1. The
%   diagnostics stored by clspl2_corr and clspl2_ttest are reset. The
%   refits of clspl2_corr and clspl2_ttest('simulate', true) reuse all
%   fitted settings, r_max and cond_tolerance with the stored A_base.
%
%   Returns:
%
%   the refitted model (see help clspl2); MATLAB structs are values, so
%   assign the result.
%
%   Errors:
%
%   'clspl2_solve() requires a CLSP model.' (mclspl2:input) for a struct
%   that is not a model of clspl2; otherwise the errors of clspl2.
%
%   Examples:
%
%     model = clspl2('C', [1 2; 0 1], 'M', [1 1], 'b', [3 1 2]);
%     model = clspl2_solve(model, 'b', [1 1 1]);   % a new right-hand side
%     model = clspl2_solve(model, 'bounds', [0 Inf]);   % now bounded
%     model.x'
%
%   See also CLSPL2, CLSPL2_CORR, CLSPL2_TTEST, CLSPL2_SUMMARY.
if ~isstruct(model) || ~isfield(model, 'A_base')
    error('mclspl2:input', 'clspl2_solve() requires a CLSP model.');
end
d = struct('problem', '', 'C', [], 'S', [], 'M', [], 'b', {{}}, ...
           'm', [], 'p', [], 'i', 1, 'j', 1, 'zero_diagonal', false, ...
           'r', 1, 'Z', [], 'rcond', [], 'tolerance', [], ...
           'iteration_limit', [], 'final', [], 'alpha', [], ...
           'cond_tolerance', [], 'bounds', [], 'slack_sign', [], ...
           'scale', []);
model = solve_core_(model, opts_(d, varargin, 'clspl2_solve'));
end
