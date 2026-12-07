function varargout = helpers_(name, varargin)
% HELPERS_ Numerical helpers of mclspl2 (one file for all, called by name):
%   helpers_('pinv', X)          Moore-Penrose pseudoinverse (scipy cutoff)
%   helpers_('cond', X, tol)     sigma_max / sigma_min over sigma >
%                                tol*sigma_max (tol = []: 1e-14)
%   helpers_('nrmse', res, b)    ||res|| / sqrt(n) / population SD of b
%                                (Inf if the SD is 0), range-safe
%   helpers_('r2', res, b)       R^2 of the M rows (NaN if sd(b) = 0),
%                                range-safe
%   helpers_('norm2', X)         ||X(:)||_2 without overflow or underflow
%                                (0 for an empty X)
%   helpers_('colnorm', X)       range-safe Euclidean length of each column
%                                (0 for a column of no rows)
%   helpers_('in_Z', Z, u)       projection of u on the range of Z
%   helpers_('isdiag', Z, tol)   Z is diagonal up to tol
%   helpers_('sd', v)            sample SD (NaN for fewer than 2 values)
%   helpers_('fmt', x)           a number for messages (%.3e)
%   helpers_('rowmajor', v, m, p) v as an m x p matrix stored row by row
%   helpers_('fitted', model, f) error unless model is a fitted CLSP model
%   helpers_('show', v)          a value of any type for messages
%   helpers_('flag', v, name)    error unless v is true or false
%   helpers_('seed', v)          error unless v is an integer in [0, 2^32)
switch name
    case 'pinv'
        X = varargin{1};
        if isempty(X)
            varargout{1} = zeros(size(X, 2), size(X, 1));
            return;
        end
        [U, S, V] = svd(X, 'econ');
        s = diag(S);
        k = s > max(size(X)) * eps * max([s; 0]);
        s_k = reshape(s(k), 1, []);                    % 1 x 0 if none kept
        varargout{1} = (V(:, k) ./ s_k) * U(:, k).';
    case 'cond'
        X = varargin{1};
        tol = varargin{2};
        if isempty(tol), tol = 1e-14; end
        if isempty(X) || size(X, 1) == 0 || size(X, 2) == 0
            varargout{1} = NaN;
            return;
        end
        s = svd(X);
        smax = max(s);
        s = s(s > tol * smax);
        if isempty(s)
            varargout{1} = NaN;
        else
            varargout{1} = smax / min(s);
        end
    case 'nrmse'
        res = varargin{1}; b = varargin{2};
        sdb = popsd_(b);
        if sdb > 0 && isfinite(sdb)
            varargout{1} = norm2_(res) / sqrt(numel(b)) / sdb;
        else
            varargout{1} = Inf;
        end
    case 'r2'
        % b and res divided by the same power of 2, that of the largest of
        % their entries (exactly), so that neither the mean of b nor the
        % squares overflow
        res = varargin{1}; b = varargin{2};
        sdb = popsd_(b);
        if sdb > 0 && isfinite(sdb)
            e = exp2_(max(abs([b(:); res(:)])));
            b_s = pow2(b(:), -e); r_s = pow2(res(:), -e);
            varargout{1} = 1 - norm(r_s)^2 / norm(b_s - mean(b_s))^2;
        else
            varargout{1} = NaN;
        end
    case 'norm2'
        varargout{1} = norm2_(varargin{1});
    case 'colnorm'
        X = varargin{1};
        c = zeros(size(X, 2), 1);
        if size(X, 1)
            for j = 1:size(X, 2), c(j) = norm2_(X(:, j)); end
        end
        varargout{1} = c;
    case 'in_Z'
        Z = varargin{1}; u = varargin{2};
        if isequal(Z, diag(diag(Z)))           % diagonal: a 0/1 mask
            u(diag(Z) <= 0.5) = 0;
            varargout{1} = u;
        else
            varargout{1} = Z * u;
        end
    case 'isdiag'
        Z = varargin{1}; tol = varargin{2};
        D = diag(diag(Z));
        varargout{1} = all(abs(Z(:) - D(:)) <= tol + 1e-5 * abs(D(:)));
    case 'sd'
        v = varargin{1};
        if numel(v) < 2
            varargout{1} = NaN;
        else
            varargout{1} = std(v);
        end
    case 'fmt'
        varargout{1} = sprintf('%.3e', varargin{1});
    case 'rowmajor'
        v = varargin{1}; m = varargin{2}; p = varargin{3};
        if isempty(p), p = 1; end
        if isempty(m), m = numel(v) / p; end
        varargout{1} = reshape(v(:), p, m).';
    case 'fitted'
        model = varargin{1};
        if ~(isstruct(model) && isscalar(model) && ...
                all(isfield(model, fieldnames(model_()))) && ...
                isnumeric(model.z) && ~isempty(model.z))
            error('mclspl2:input', '%s() requires a fitted model.', ...
                  varargin{2});
        end
    case 'show'
        varargout{1} = show_(varargin{1});
    case 'flag'
        v = varargin{1};
        if ~(isscalar(v) && (islogical(v) || (isnumeric(v) && isreal(v) && ...
                (v == 0 || v == 1))))
            error('mclspl2:input', '%s must be true or false, got %s.', ...
                  varargin{2}, show_(v));
        end
    case 'seed'
        v = varargin{1};
        if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && ...
                v >= 0 && v <= 2^32 - 1 && v == round(v))
            error('mclspl2:input', ['seed must be empty or an integer in ' ...
                  '[0, 2^32 - 1], got %s.'], show_(v));
        end
    otherwise
        error('mclspl2:internal', 'unknown helper %s', name);
end
end

function s = show_(v)
% a value for messages: numbers and text as given, other types by class
if (isnumeric(v) || islogical(v)) && numel(v) <= 10 && ismatrix(v)
    s = mat2str(v);
elseif ischar(v) && size(v, 1) <= 1
    s = ['''' v ''''];
else
    s = sprintf('a %s of size %s', class(v), mat2str(size(v)));
end
end

function s = popsd_(x)
% population SD, scaled by the power of 2 of the largest entry (exactly:
% without overflow or underflow of the squares); 0 for an empty x and for
% finite entries that are all exactly equal (the deviations from a rounded
% mean of three entries of 0.1 gave 1.4e-17: NRMSE 5.9e15 and R^2 -3.5e31
% instead of Inf and NaN)
x = x(:);
if isempty(x) || (all(isfinite(x)) && all(x == x(1)))
    s = 0;
    return;
end
e = exp2_(max(abs(x)));
a = pow2(x, -e);
s = pow2(sqrt(mean((a - mean(a)).^2)), e);
end

function n = norm2_(X)
% ||X(:)||_2, scaled by the power of 2 of the largest entry (exactly), so
% that the squares neither overflow nor underflow; 0 for an empty X
if isempty(X), n = 0; return; end
X = X(:);
mx = max(abs(X));
if ~(mx > 0 && isfinite(mx)), n = norm(X); return; end
e = exp2_(mx);
n = pow2(norm(pow2(X, -e)), e);
end

function e = exp2_(m)
% binary exponent e of m = f*2^e, 0.5 <= f < 1 (0 for m = 0 or non-finite)
if ~(m > 0 && isfinite(m)), e = 0; return; end
[~, e] = log2(m);
end
