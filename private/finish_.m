function model = finish_(model)
% FINISH_ Last part of the solve, after Step 1 and Step 2 (of every block of
% a split model): the variable and slack parts of z, the condition numbers,
% the statistics of the M rows and the sensitivity bands (range-safe).
H = @helpers_;
k = model.C_idx(1); n_x = model.C_idx(2);
m = model.spec.m; p = model.spec.p;
% (x), (y) Variable and slack components of z
model.x = H('rowmajor', model.z(1:n_x), m, p);
model.y = model.z(n_x + 1:end);

% (kappaC), (kappaB), (kappaA) Condition numbers
C_canon = model.A(1:k, :);
model.kappaC = H('cond', C_canon, model.cond_tolerance);
model.kappaB = H('cond', model.A * H('pinv', C_canon), model.cond_tolerance);
model.kappaA = H('cond', model.A, model.cond_tolerance);

% (r2_partial), (nrmse_partial) M-block-based statistics (range-safe)
model.r2_partial = NaN;
model.nrmse_partial = NaN;
if size(model.A, 1) > k
    rows = (k + 1):size(model.A, 1);
    b_M = model.b(rows);
    res = b_M - model.A(rows, 1:n_x) * model.z(1:n_x);
    model.r2_partial = H('r2', res, b_M);
    model.nrmse_partial = H('nrmse', res, b_M);
end

% (z_lower), (z_upper) Condition-weighted sensitivity band (range-safe
% norms: 0 / 0 at b = (1e-170, 1e-170) and Inf / Inf at 1e155 before)
n_b = H('norm2', model.b);
if n_b > 0 && isfinite(model.kappaA)
    dz = abs(model.z) * ...
         (model.kappaA * H('norm2', model.b - model.A * model.z) / n_b);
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
