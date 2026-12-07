function model = solve_blocks_(model, n_blk, br, bc, lb_z, ub_z, cut)
% SOLVE_BLOCKS_ Solve the blocks of a split model apart and assemble it.
% Each block is solved as a model of its own (its rows, columns, bounds and
% the diagonal of Z, r = 1, the settings of the model): Step 1 and Step 2,
% with all their tolerances, at the scales of its own rows and unknowns,
% and with the absolute singular-value cutoff `cut` of the whole model. An
% unknown in no row takes its anchor 0 clipped to its bounds (the exact
% minimizer, also of the whole model); a zero row adds b_i^2 to rho^2 and
% residual^2. zhat0, zhat, z, fixed and fixed_at are assembled; rank adds
% up; the discarded singular values are joined (padded with zeros to
% min(m, n) - rank values); rho = sqrt(sum rho_k^2 + sum b_i^2) over the
% zero rows; the statuses are combined: the first step1 status that is not
% 'converged', the first fallback (else 'optimal_inaccurate' if one is,
% else 'optimal'), the solvers that ran (else the first label 'none
% (...)'), the retries joined, polish if every block that ran a solver was
% polished, and the largest tol_v and kkt_error; residual, bound_error and
% eq_error are of the whole model.
H = @helpers_;
A = model.A;
[m, n] = size(A);
free = diag(model.Z) > 0.5;
bounded = any(isfinite(lb_z)) || any(isfinite(ub_z));
% unknowns in no row: the anchor 0 clipped to the bounds; fixed as by
% Step 1 of the whole model (at a bound that excludes 0 or lb = ub, or both
% bounds finite on one side of 0)
z_0 = free .* min(max(zeros(n, 1), lb_z), ub_z);
in_F = free & (lb_z < ub_z) & (isinf(lb_z) | isinf(ub_z) | ...
                               ((lb_z < 0) & (ub_z > 0)));
fix = bounded & (free & (~in_F | (z_0 ~= 0)));
fat = double(fix);
zhat0 = zeros(n, 1); zhat = z_0; z = z_0;
r_out = true(m, 1);                                    % zero rows
rank = 0;
svs = zeros(0, 1); rhos = zeros(0, 1); tvs = zeros(0, 1);
kkts = zeros(0, 1); eqs = zeros(0, 1);
step1 = 'converged'; fin = ''; names = {}; retry = {}; s_1 = '';
n_run = 0; n_pol = 0; n_inc = 0;
dZ = diag(model.Z);
o = struct('problem', '', 'C', [], 'S', [], 'M', [], 'b', [], ...
           'm', [], 'p', [], 'i', 1, 'j', 1, 'zero_diagonal', false, ...
           'r', 1, 'Z', [], 'rcond', model.rcond, ...
           'tolerance', model.tolerance, ...
           'iteration_limit', model.iteration_limit, 'final', model.final, ...
           'alpha', [], 'cond_tolerance', model.cond_tolerance, ...
           'bounds', [], 'slack_sign', false, 'scale', model.scale);
for kb = 1:n_blk
    R = ix_(br == kb);
    Jc = ix_(bc == kb);
    obj = model_();
    obj.A_base = A(R, Jc);
    obj.C_idx = [numel(R), numel(Jc)];                 % all columns in x
    obj.S_idx = [numel(Jc) + 1, numel(Jc)];            % (no S)
    obj.spec = struct('problem', '', 'C', [], 'S', [], 'M', [], 'm', [], ...
                      'p', [], 'i', 1, 'j', 1, 'zero_diagonal', false);
    o.b = model.b(R);
    o.Z = diag(dZ(Jc));
    o.bounds = [lb_z(Jc), ub_z(Jc)];
    obj = solve_core_(obj, o, struct('cut', cut));
    zhat0(Jc) = obj.zhat0;
    zhat(Jc) = obj.zhat;
    z(Jc) = obj.z;
    fix(Jc) = obj.fixed;
    fat(Jc) = obj.fixed_at;
    rank = rank + obj.rank;
    r_out(R) = false;
    s = obj.status;
    svs = [svs; obj.sv_discarded(:)];                  %#ok<AGROW>
    if isnan(obj.rho), rhos = [rhos; 0];               %#ok<AGROW>
    else, rhos = [rhos; obj.rho]; end                  %#ok<AGROW>
    tvs = [tvs; s.tol_v];                              %#ok<AGROW>
    kkts = [kkts; s.kkt_error];                        %#ok<AGROW>
    eqs = [eqs; s.eq_error];                           %#ok<AGROW>
    if strcmp(step1, 'converged') && ~strcmp(s.step1, 'converged')
        step1 = s.step1;
    end
    if isempty(fin) && strncmp(s.final, 'fallback', 8), fin = s.final; end
    n_inc = n_inc + strcmp(s.final, 'optimal_inaccurate');
    if kb == 1, s_1 = s.solver; end
    if ~strncmp(s.solver, 'none', 4)                   % the solvers that ran
        n_run = n_run + 1;
        n_pol = n_pol + isequal(s.polish, true);
        if ~any(strcmp(names, s.solver))
            names{end + 1} = s.solver;                 %#ok<AGROW>
        end
    end
    if ~isempty(s.retry), retry{end + 1} = s.retry; end %#ok<AGROW>
end
if isempty(fin)
    if n_inc, fin = 'optimal_inaccurate'; else, fin = 'optimal'; end
end
model.zhat0 = zhat0;
model.zhat = zhat;
model.z = z;
model.rank = rank;
svs = sort(svs, 'descend');
model.sv_discarded = [svs; zeros(max(0, min(m, n) - rank - numel(svs)), 1)];
model.fixed = fix;
model.fixed_at = fat;
model.r = 1;
model.nrmse = H('nrmse', model.b - A * z, model.b);
st = struct('step1', step1, 'rho', 'skipped', 'final', 'skipped', ...
            'solver', '', 'retry', '', 'polish', [], 'tol_v', NaN, ...
            'kkt_error', max(kkts), 'bound_error', NaN, 'eq_error', NaN, ...
            'scale', model.scale);
if model.final
    model.rho = H('norm2', [rhos; model.b(r_out)]);
    if bounded, st.rho = 'bvls'; else, st.rho = 'pinv'; end
    st.final = fin;
    if isempty(names), st.solver = s_1;
    else, st.solver = strjoin(names, ', '); end
    st.retry = strjoin(retry, '; ');
    st.polish = n_run > 0 && n_pol == n_run;
    st.tol_v = max(tvs);
    st.eq_error = H('norm2', eqs);
else
    model.rho = NaN;
end
model.residual = H('norm2', model.b - A * z);
st.bound_error = max([lb_z - z; z - ub_z; 0]);
model.status = st;
end
