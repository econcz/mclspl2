function test_mclspl2()
%TEST_MCLSPL2 Tests of mclspl2 (MATLAB and GNU Octave): reference fits of
%   pyclsp 5.0.0 at alpha = 1, the AP (TM) problem, bounds, slack signs,
%   refits, scaling, errors, corr and ttest.
addpath(fileparts(fileparts(mfilename('fullpath'))));
warning('off', 'mclspl2:warn');
n = 0; fails = {};
    function check(cond, name)
        n = n + 1;
        if ~cond, fails{end + 1} = name; end
    end
    function ok = throws(f)
        ok = false;
        try, f(); catch err, ok = strncmp(err.identifier, 'mclspl2:', 8); end
    end
rel = @(a, b) max([abs(a(:) - b(:)) ./ (1 + abs(b(:))); 0]);

% pyclsp 5.0.0 reference fits (alpha = 1)
m = clspl2('C', [-0.541488116538265 0.3111736661145095; -0.2742882980112428 0.316059003159224], ...
         'M', [1.3192331161544577 -0.1225495063083302; -1.0135762770076437 2.3962777896923093; 0.14657825374592434 1.6827649096904114; -1.415636492287258 0.8840811005118082], ...
         'b', [-1.7848317550135242, -1.392425411969428, 1.3071325158552192, -1.0991415606307162, -2.078481814664576, 0.8294750821445186], ...
         'scale', true, 'r', 3);
check(rel(m.z, [1.5249405995200183, -3.082184151128515, -1.082339769272184, -7.832271479979495, -2.8845863899145083, -5.713137399705218]) < 1e-7, 'gen_000 z');
check(strcmp(m.status.solver, 'none (anchor feasible)'), 'gen_000 solver');
m = clspl2('C', [-0.4629798158455687 1.55165900937548], ...
         'M', [1.0182136149699057 -1.508473205662322; -0.3927616334887533 1.7046601244650605; 0.706766784195091 -0.09288693888702661; 0.3459298542761907 -0.2386930462623588], ...
         'b', [2.9646491226899925, -2.6139766131218867, -2.81362059394886, 1.2893066301469231, -0.3719827460250171], ...
         'bounds', [0 Inf; -0.5 2], 'scale', true);
check(rel(m.z, [0.0, 0.4854595414985728]) < 1e-7, 'gen_003 z');
check(abs(m.rho - 4.8513084270928015) < 1e-7, 'gen_003 rho');
check(strcmp(m.status.final, 'optimal'), 'gen_003 final');
m = clspl2('problem', 'ap', 'm', 4, 'p', 5, 'b', [7.804950074069611, 13.381680804518046, 16.860504454162797, 11.765393748094503, 7.025837330690679, 14.786876897792258, 6.311146315922695, 11.64737319365107, 10.041295342788256, 1.078411564657491, 4.210668072368682, 1.5470791102248755], ...
         'M', full(sparse([1 2 3], [18 7 6], 1, 3, 20)), 'bounds', [0 Inf]);
check(rel(reshape(m.x.', [], 1), [0.9183988447128233, 2.617549046365419, 0.7677711318674025, 1.9513752569198444, 1.5498557942041413, 1.5470791102248798, 4.210668072368687, 1.8860816115117698, 3.0696857365642125, 2.668166273848509, 2.7295097207314614, 4.4286599223840515, 2.5788820078860395, 3.762486132938481, 3.3609666702227776, 1.8308496550215243, 3.529999856674115, 1.078411564657491, 2.8638260672285445, 2.4623066045128414]) < 1e-7, 'ap_152 x');
m = clspl2('C', [1 2 3; 2 4 6], 'b', [1 2]);              % rank 1
check(m.rank == 1 && all(isfinite(m.z)), 'rank-deficient C');
m = clspl2('C', [-1.2874519260819193 -0.4693462120951304; 1.4333639086653684 0.6314292813621819], ...
         'S', [-1 0; 0 -1], 'b', [-1.0278189146352303, 2.3891454320310026], 'slack_sign', true);
check(rel(m.z, [-3.3692723367065502, 11.432062165945576, 0.0, 0.0]) < 1e-7, 'gen_014 z');

% AP (TM) table with x >= 0
m = clspl2('problem', 'ap', 'm', 3, 'p', 3, 'b', [6 5 6 3 6 8], 'bounds', [0 Inf]);
check(max(abs(m.x(:) - reshape([10 19 25; 7 16 22; 10 19 25] / 9, [], 1))) < 1e-12, 'AP x');
check(isequal(size(m.x), [3 3]) && m.rank == 5, 'AP shape and rank');
g = clspl2('problem', 'ap', 'm', 4, 'p', 4, 'i', 2, 'j', 2, 'b', [10 6 7 9]);
check(abs(sum(sum(g.x(1:2, :))) - 10) < 1e-10, 'grouped totals');

% Step 2 at alpha = 1: the exact minimizer by dual Newton
m = clspl2('C', [1 2], 'b', 5, 'bounds', [0 0.5; 0 Inf]);
check(max(abs(m.z - [0.5; 2.25])) < 1e-12, 'dual Newton z');
check(strcmp(m.status.solver, 'dual Newton (MATLAB)'), 'dual Newton solver');
f = clspl2('C', [1 2], 'b', 5, 'final', false);
check(strcmp(f.status.final, 'skipped') && isnan(f.rho), 'final = false');
e = clspl2('C', zeros(0, 3), 'M', zeros(0, 3), 'b', zeros(0, 1), 'bounds', [1 2]);
check(isequal(e.z, [1; 1; 1]), 'empty design');

% refits, r > 1, Z and scaling
C = [1 2 0.5; 0 1 1]; M = [1 1 1; 2 0 1];
m = clspl2('C', C, 'M', M, 'b', [3 2 2.5 2]);
m = clspl2_solve(m, 'b', [1 1 1 1]);
n1 = clspl2('C', C, 'M', M, 'b', [1 1 1 1]);
check(rel(m.z, n1.z) < 1e-12, 'refit with a new b');
z = clspl2('C', C, 'M', M, 'b', [3 2 2.5 2], 'Z', diag([1 1 0]));
check(z.z(3) == 0, 'Z mask');
a = clspl2('C', C, 'M', M, 'b', [3 2 2.5 2], 'bounds', [0 Inf], 'scale', true);
b = clspl2('C', 1e6 * C, 'M', 1e6 * M, 'b', 1e6 * [3 2 2.5 2], 'bounds', [0 Inf], 'scale', true);
check(rel(a.z, b.z) < 1e-7, 'scale invariance');

% errors
check(throws(@() clspl2('problem', 'ap', 'm', 2.5, 'p', 2, 'b', ones(4, 1))), 'm whole');
check(throws(@() clspl2('C', [1 1], 'b', 1, 'bounds', [2 1])), 'bounds lo > hi');
check(throws(@() clspl2('C', [1 1], 'b', 1, 'alpha', 0.5)), 'alpha ~= 1');
check(throws(@() clspl2('C', [1 1], 'b', [1 2])), 'rows of A and b');
check(throws(@() clspl2('C', [1 NaN], 'b', 1)), 'NaN in C');
check(throws(@() clspl2('C', [1 1], 'b', 1, 'Z', [1 1; 0 1])), 'Z not idempotent');
check(throws(@() clspl2('b', 1)), 'no C or M');
check(throws(@() clspl2('C', [1 1], 'b', 1, 'colour', 1)), 'unknown option');

% corr (pyclsp 5.0.0 reference)
m = clspl2('C', [1 2 0.5; 0 1 1; 1 -1 2], 'M', [1 1 1; 2 0 1], ...
         'b', [3 2 1 2.5 2], 'bounds', [0 Inf]);
[c, m] = clspl2_corr(m);
check(abs(c.rmsa - 0.475594865605671) < 1e-12, 'corr rmsa');
check(rel(c.rmsa_i, [0.545544725589981, 0.5824823725107175, 0.2041241452319315]) < 1e-12, 'corr rmsa_i');
check(rel(c.rmsa_dkappaA, [-0.16848433385560124, 1.130080063420698, 1.210971167335059]) < 1e-9, 'corr dkappaA');
check(rel(c.rmsa_dnrmse, [-0.07858594703023095, -0.05248441336002954, -0.14283520365055127]) < 1e-9, 'corr dnrmse');
check(isequal(c.constraint(:).', [1 2 3]) && c.failures == 0, 'corr constraints');

% ttest
[t1, m] = clspl2_ttest(m, 'sample_size', 30, 'seed', 1);
[t2, m] = clspl2_ttest(m, 'sample_size', 30, 'seed', 1);
check(isequal(t1, t2), 'ttest reproducible');
check(t1.p_two_sided >= 0 && t1.p_two_sided <= 1 && ...
      abs(t1.p_one_left + t1.p_one_right - 1) < 1e-12, 'ttest p-values');
[s, m] = clspl2_ttest(m, 'sample_size', 10, 'simulate', true, 'partial', true);
check(s.failures == 0 && isfinite(s.mean_null), 'ttest simulate');
check(throws(@() clspl2_ttest(m, 'sample_size', 1)), 'ttest sample_size');
zz = clspl2('C', [1 1], 'M', [1 0], 'b', [1 1]);
r = clspl2_ttest(zz, 'sample_size', 5);
check(isnan(r.p_two_sided), 'ttest sd(b) = 0');

% regressions of the 1.0.0 release check
q = clspl2('C', [1 2], 'b', -1, 'bounds', [-0.4 Inf; -Inf 2], 'Z', diag([1 0]));
check(max(abs(q.z - [-0.4; 0])) < 1e-10 && strcmp(q.status.final, ...
      'optimal'), 'M1 masked column');
E = eye(9);                                            % equal bounds, rank 5
C9 = [kron(eye(3), ones(1, 3)); kron(ones(1, 3), eye(3)); E([2 4 9], :)];
B9 = [zeros(9, 1), Inf(9, 1)]; B9([2 4 9], :) = [2 2; 1 1; 3 3];
q = clspl2('C', C9, 'b', [6 5 6 3 6 8 2 1 3], 'bounds', B9);
check(max(abs(q.z - [7/6; 2; 17/6; 1; 11/6; 13/6; 5/6; 13/6; 3])) < 1e-9 && ...
      strcmp(q.status.step1, 'converged'), 'O2 equal bounds');
q = clspl2('C', 1, 'b', 1);
check(throws(@() clspl2_solve(q, 'b', 'x')), 'M2 text b in a refit');
check(throws(@() clspl2('C', 'ab', 'b', [1 2])), 'M2 text C');
check(throws(@() clspl2('C', [1 2], 'b', 5, 'r', 1 + 1i)), 'M4 complex r');
check(throws(@() clspl2_corr(struct())) && ...
      throws(@() clspl2_ttest(struct('A_base', []))) && ...
      throws(@() clspl2_summary(struct())), 'M3 not a fitted model');
check(throws(@() clspl2_ttest(q, 'seed', Inf)) && ...
      throws(@() clspl2_ttest(q, 'distribution', struct())), 'M3 options');
d7 = 2^-27; C7 = [1 1 0; d7 0 1];                      % genuine small sv
q = clspl2('C', C7, 'b', [1 1], 'bounds', [-Inf Inf; -Inf Inf; 0 0]);
check(norm(C7 * q.z - [1; 1]) < 1e-6, 'M7 free-set direction kept');
q = clspl2('C', [1; 2], 'b', [-1 -1], 'bounds', [0 Inf]);
check(abs(q.z) < 1e-12 && abs(q.residual - sqrt(2)) < 1e-12, ...
      'M8 single variable at its bound');
q = clspl2('C', sparse(eye(2)), 'b', [1 1]);
check(max(abs(q.z - [1; 1])) < 1e-12, 'M10 sparse C');
H = 2^44; v = d7 * H / 2; C11 = [1 1 1 0; 0 d7 0 1];   % large fixed offsets
q = clspl2('C', C11, 'b', [0 1], 'bounds', [-Inf Inf; -Inf Inf; -H -H; -v -v], ...
           'final', false);
check(norm(C11 * q.zhat - [0; 1]) < 1e-6, 'M11 direction under large offsets');
un = 1e-12; C13 = un * [1 1 0; 1e-9 0 1];             % tiny units
q = clspl2('C', C13, 'b', un * [1 1], 'bounds', [-Inf Inf; -Inf Inf; 0 0], 'final', false);
check(norm(C13 * q.zhat - un * [1; 1]) / un < 1e-6, 'M13 Step 1 in tiny units');
q = clspl2('C', [1 0], 'b', -1, 'bounds', [0 Inf], 'final', false);
check(isequal(q.zhat, [0; 0]) && abs(q.residual - 1) < 1e-12, ...
      'M12 zero free column');

% summary
s = clspl2_summary(m);
check(strcmp(s.inverse, 'Moore-Penrose') && strcmp(s.x_bounds, '[0, Inf]'), 'summary');
q = clspl2('C', eye(2), 'b', [1 2], 'Z', ones(2) / 2, 'tolerance', 0.3, 'final', false);
s = clspl2_summary(q);                                 % Z = I within tolerance?
check(strcmp(s.inverse, 'Bott-Duffin'), 'M17 summary inverse (np.allclose)');

% a sample size above 2^31 - 1 (as pyclsp), the RNG state kept
q = clspl2('C', eye(2), 'b', [1 2]);
st = rng;
check(throws(@() clspl2_ttest(q, 'sample_size', 2^100)) && isequal(st, rng), ...
      'M16 ttest sample_size bound');

% 1.0.1: corr refits with the fitted cond_tolerance, a surplus RHS entry,
% the Z message, a bounded fit in other units
C = diag([1 1e-8 1e-10]);
q = clspl2('C', C, 'b', ones(3, 1), 'cond_tolerance', 1e-6);
ref = zeros(3, 1);
for k = 1:3
    t = clspl2('C', C(setdiff(1:3, k), :), 'b', ones(2, 1), 'cond_tolerance', 1e-6);
    ref(k) = t.kappaA - q.kappaA;
end
[~, q2] = clspl2_corr(q);
check(isequal(q.cond_tolerance, 1e-6) && ...
      max(abs(q2.rmsa_dkappaA(:) - ref)) < 1e-8, '1.0.1 corr cond_tolerance');
check(throws(@() clspl2('problem', 'ap', 'm', 2, 'p', 2, 'b', [1 1 1 1 999], ...
                     'zero_diagonal', true)), '1.0.1 zero_diagonal surplus b');
q = clspl2('problem', 'ap', 'm', 2, 'p', 2, 'b', [1 1 1 1], 'zero_diagonal', true);
check(numel(q.b) == 6 && all(q.b(5:6) == 0), '1.0.1 zero_diagonal b');
msg = '';
try, clspl2('C', 1, 'b', 1, 'Z', 2); catch err, msg = err.message; end
check(~isempty(strfind(msg, 'not symmetric and idempotent')), '1.0.1 Z message');
C = [1 2 0 1 3 1; 0 1 1 2 1 0; 2 0 1 1 0 1; 1 1 2 0 1 2];
b = C * [1; -1; 2; -0.5; 1; 0.3];
q = clspl2('C', C, 'b', b, 'bounds', [0 Inf]);
for s = [1e-9 1e9]
    t = clspl2('C', C, 'b', b * s, 'bounds', [0 Inf]);
    check(max(abs(t.x(:) / s - q.x(:))) < 1e-8, sprintf('1.0.1 units %g', s));
end
% the projector check is absolute (a relative 1e-5 accepted Z = 0.999995)
check(throws(@() clspl2('C', 1, 'b', 1, 'Z', 0.999995, 'tolerance', 1e-12)), ...
      '1.0.1 Z absolute');
P = [1 1; 1 -1; 0 2];
Z = P * ((P.' * P) \ P.');
q = clspl2('C', eye(3), 'b', [1; 2; 3], 'Z', Z);
check(max(abs(q.z(:) - Z * [1; 2; 3])) < 1e-8, '1.0.1 Z computed projector');

if isempty(fails)
    fprintf('mclspl2: all %d tests passed\n', n);
else
    fprintf('mclspl2: %d of %d tests failed:\n', numel(fails), n);
    fprintf('  %s\n', fails{:});
    error('mclspl2:test', 'tests failed');
end
end
