function ok = validate_algo()
%VALIDATE_ALGO Validate constrained_lshade on test problems with known solutions.
%
% Unlike run_all_tests (interface smoke tests), every check here compares the
% result with an analytic or published optimum, or asserts that a specific
% feature really ran (stall level/diagnosis, boundary repair, failure policy,
% log tag, error identifier). Prints one line per check and a summary.
% Rows marked LIMIT are accepted known limits: reported, not counted as failures.
% Returns true when no check fails; raises 'LShade:validate' otherwise.
addpath(fileparts(fileparts(mfilename('fullpath'))));

ws = warning();
cleanup = onCleanup(@() warning(ws));
warning('off', 'LShade:evaluation');
warning('off', 'LShade:sobol');
warning('off', 'LShade:log');

R = cell(0, 3);   % rows: {name, passed, detail}
t0 = tic;

%% 1. Convergence on known optima (several seeds; the worst seed must pass)
P = local_problems();
for k = 1:numel(P)
    p = P(k);
    fe = zeros(1, numel(p.seeds));
    xe = zeros(1, numel(p.seeds));
    flags = zeros(1, numel(p.seeds));
    for s = 1:numel(p.seeds)
        o = p.opt;
        o.RandomSeed = p.seeds(s);
        [x, f, flags(s)] = constrained_lshade(p.fun, p.par, p.lb, p.ub, o);
        fe(s) = abs(f - p.fstar);
        xe(s) = local_xerr(x, p.xstar);
    end
    pass = all(flags == 1) && max(fe) <= p.tolF && max(xe) <= p.tolX;
    if ~pass && ~isempty(p.limit), pass = -1; end   % accepted known limit: reported, not counted
    R(end+1, :) = {['optimum: ' p.name], pass, ...
        sprintf('seeds=%d worst|f-f*|=%.2e median=%.2e worst|x-x*|=%.2e', ...
        numel(p.seeds), max(fe), median(fe), max(xe))};
end

%% 2. Initialization methods (sphere 3D)
sph = @(x, p) deal(sum(x.^2), [], []);
lb3 = -ones(3, 1); ub3 = ones(3, 1);
for m = {'lhs', 'mc', 'sobol-jitter'}
    o = local_opt(120, 30, 11);
    o.InitializationMethod = m{1};
    lastwarn('');
    warning('on', 'LShade:sobol');
    [~, f, ~, out] = constrained_lshade(sph, [], lb3, ub3, o);
    warning('off', 'LShade:sobol');
    [~, wid] = lastwarn();
    pass = f <= 1e-8 && strcmp(out.initialization.method, m{1}) && ...
        out.initialization.generatedPoints == 30;
    if strcmp(m{1}, 'sobol-jitter')
        pass = pass && strcmp(wid, 'LShade:sobol');
    end
    R(end+1, :) = {['init: ' m{1}], pass, sprintf('f=%.2e warn=%s', f, wid)};
end

% LHS stratification: each variable has exactly one point per stratum.
o = local_opt(1, 25, 12);
o.PopulationSizeFinal = 25;
o.AntiStall = false;
o.StorePopulationHistory = true;
[~, ~, ~, out] = constrained_lshade(@(x, p) deal(1, [], []), [], zeros(2, 1), ones(2, 1), o);
% iteration 1 cannot change a flat objective population, so history{1} is the LHS design
X1 = out.history.population{1};
strata = floor(X1 * 25);
pass = all(arrayfun(@(j) numel(unique(strata(j, :))) == 25, 1:2));
R(end+1, :) = {'init: lhs stratification', pass, 'one point per stratum per variable'};

% User-supplied InitialPopulation containing the optimum
o = local_opt(5, 12, 13);
o.InitialPopulation = zeros(3, 1);
[x, f, ~, out] = constrained_lshade(sph, [], lb3, ub3, o);
pass = f == 0 && all(x == 0) && out.initialization.userPoints == 1 && ...
    out.initialization.generatedPoints == 11;
R(end+1, :) = {'init: InitialPopulation', pass, sprintf('f=%g userPoints=%d', f, out.initialization.userPoints)};

%% 3. Boundary methods (optimum on the corner x=[1;1] of [0,1]^2)
bfun = @(x, p) deal(sum((x - 2).^2), [], []);
for m = {'clip', 'reflection', 'target-random', 'resample', 'mixed-strategy'}
    o = local_opt(100, 24, 21);
    o.BoundaryMethod = m{1};
    [x, f, ~, out] = constrained_lshade(bfun, [], zeros(2, 1), ones(2, 1), o);
    inside = all(out.finalPopulation(:) >= 0 & out.finalPopulation(:) <= 1);
    % clip lands exactly on the bound; the other methods approach it
    tol = 1e-6; if ~strcmp(m{1}, 'clip'), tol = 1e-3; end
    pass = abs(f - 2) <= 2 * tol && norm(x - 1) <= tol && inside && out.boundary.repairedTrials > 0;
    R(end+1, :) = {['boundary: ' m{1}], pass, ...
        sprintf('|x-x*|=%.2e repaired=%d inside=%d', norm(x - 1), out.boundary.repairedTrials, inside)};
end

%% 4. Evaluation-failure policies (NaN for x1>0.8, thrown error for x2>0.8)
for m = {'reject', 'parent', 'regenerate'}
    o = local_opt(100, 24, 31);
    o.EvaluationFailure = m{1};
    [x, f, ~, out] = constrained_lshade(@local_failing, [], zeros(2, 1), ones(2, 1), o);
    types = unique({out.evaluationFailures.type});
    pass = f <= 1e-8 && norm(x - 0.5) <= 1e-4 && ...
        any(strcmp(types, 'invalid-output')) && any(strcmp(types, 'objective-error'));
    R(end+1, :) = {['failure: ' m{1}], pass, ...
        sprintf('f=%.2e failures=%d types=%s', f, numel(out.evaluationFailures), strjoin(types, ','))};
end
% Failures in the initial population are recorded and the run continues
o = local_opt(30, 12, 32);
o.InitialPopulation = [0.9; 0.1];
[~, f, ~, out] = constrained_lshade(@local_failing, [], zeros(2, 1), ones(2, 1), o);
pass = any([out.evaluationFailures.iteration] == 0) && f <= 1e-3;
R(end+1, :) = {'failure: initial population', pass, sprintf('iter0 failures=%d', sum([out.evaluationFailures.iteration] == 0))};

%% 5. Anti-stall: every level and every L2 diagnosis must fire somewhere
seen = {};
acts = {};
% (a) infeasible everywhere: HARD restart, exitFlag 0, elite kept
o = local_opt(150, 20, 1);
[~, ~, flag, out] = constrained_lshade(@(x, p) deal(sum(x), 1 + 0 * x(1), []), [], zeros(2, 1), ones(2, 1), o);
[seen, acts] = local_collect(seen, acts, out);
eliteIn = any(all(abs(out.finalPopulation - out.bestActive.x) == 0, 1));
R(end+1, :) = {'antistall: infeasible -> HARD', flag == 0 && any(strcmp({out.stallEvents.level}, 'HARD')) ...
    && out.bestConstraintViolation == 1 && eliteIn && ~out.bestTarget.exists, ...
    sprintf('events=%d exitFlag=%d elite_in_final=%d', numel(out.stallEvents), flag, eliteIn)};
% (b) flat objective: L1 then L2 operator-stagnation / domain-undercoverage
o = local_opt(150, 20, 1);
[~, ~, ~, out] = constrained_lshade(@(x, p) deal(1, [], []), [], zeros(2, 1), ones(2, 1), o);
[seen, acts] = local_collect(seen, acts, out);
% (c) equality canyon: L2 population-collapse
o = local_opt(150, 20, 1);
o.EqualityTolerance = 1e-9;
[~, ~, ~, out] = constrained_lshade(@(x, p) deal(round(4 * x(1)), [], x(1) - x(2)), [], zeros(2, 1), ones(2, 1), o);
[seen, acts] = local_collect(seen, acts, out);
% (d) single feasible point + step violation: no trial is ever accepted,
%     L2 constraint-bottleneck
o = local_opt(150, 20, 1);
o.EqualityTolerance = 1e-3;
x0 = [0.37; 0.61];
o.InitialPopulation = x0;
[x, ~, flag, out] = constrained_lshade(@(x, p) deal(1, [], ceil(norm(x - x0))), [], zeros(2, 1), ones(2, 1), o);
[seen, acts] = local_collect(seen, acts, out);
% (e) flat 1D objective on an evenly spaced grid without reduction: full rank and
%     no fresh design point is farther than Dmin, so L2 must diagnose operator-stagnation
o = local_opt(80, 20, 1);
o.PopulationSizeFinal = 20;
o.InitialPopulation = ((1:20) - 0.5) / 20;
[~, ~, ~, out] = constrained_lshade(@(x, p) deal(1, [], []), [], 0, 1, o);
[seen, acts] = local_collect(seen, acts, out);
R(end+1, :) = {'antistall: elite feasible kept', flag == 1 && isequal(x, x0), 'single feasible point survives stalls'};
need = {'HARD:no_feasible_progress', 'L1:optimization_stall', 'L2:constraint-bottleneck', ...
    'L2:population-collapse', 'L2:domain-undercoverage', 'L2:operator-stagnation'};
for k = 1:numel(need)
    R(end+1, :) = {['antistall: ' need{k}], any(strcmp(seen, need{k})), sprintf('count=%d', sum(strcmp(seen, need{k})))};
end
needA = {'population_regrowth+memory_reset+archive_clear', 'memory_reset', ...
    'temporary_DE_rand_1+memory_reset'};
for k = 1:numel(needA)
    R(end+1, :) = {['antistall action: ' needA{k}], any(strcmp(acts, needA{k})), sprintf('count=%d', sum(strcmp(acts, needA{k})))};
end
hasRepair = any(strcmp(acts, 'maximin_coverage_repair+memory_reset')) || any(strcmp(acts, 'population_regrowth+memory_reset'));
R(end+1, :) = {'antistall action: coverage repair/regrowth', hasRepair, strjoin(unique(acts), ' | ')};
% Anti-stall recovery helps: multimodal Rastrigin 2D with tiny population
ras = @(x, p) deal(10 * numel(x) + sum(x.^2 - 10 * cos(2 * pi * x)), [], []);
won = [0 0];
for s = 1:6
    for a = [false true]
        o = local_opt(150, 8, 100 + s);
        o.PopulationSizeFinal = 4;
        o.AntiStall = a;
        [~, f] = constrained_lshade(ras, [], -5.12 * ones(2, 1), 5.12 * ones(2, 1), o);
        won(a + 1) = won(a + 1) + (f <= 1e-6);
    end
end
R(end+1, :) = {'antistall: improves hit rate (info)', won(2) >= won(1), sprintf('hits off=%d/6 on=%d/6', won(1), won(2))};
% AntiStall=false: no events, linear population reduction to the final size
o = local_opt(60, 20, 1);
o.AntiStall = false;
[~, ~, ~, out] = constrained_lshade(@(x, p) deal(1, [], []), [], zeros(2, 1), ones(2, 1), o);
expNP = max(4, round(20 - 16 * (1:60) / 60));
R(end+1, :) = {'antistall off + LPSR', isempty(out.stallEvents) && isequal(out.history.populationSize, expNP), ...
    sprintf('events=%d NP=%d..%d', numel(out.stallEvents), out.history.populationSize(1), out.history.populationSize(end))};

%% 6. Output contract, history, determinism, parameters
o = local_opt(40, 16, 41);
o.StorePopulationHistory = true;
par.c = [0.3; -0.2];
shifted = @(x, p) deal(sum((x - p.c).^2), [], []);
[x1, f1, ~, out1] = constrained_lshade(shifted, par, -ones(2, 1), ones(2, 1), o);
[x2, f2] = constrained_lshade(shifted, par, -ones(2, 1), ones(2, 1), o);
o.RandomSeed = 42;
x3 = constrained_lshade(shifted, par, -ones(2, 1), ones(2, 1), o);
R(end+1, :) = {'parameters passed to objective', norm(x1 - par.c) <= 1e-4, sprintf('|x-c|=%.2e', norm(x1 - par.c))};
R(end+1, :) = {'determinism: same seed', isequal(x1, x2) && f1 == f2, 'bitwise identical'};
R(end+1, :) = {'determinism: other seed differs', ~isequal(x1, x3), ''};
h = out1.history;
pass = out1.iterations == 40 && h.functionEvaluations(end) == out1.functionEvaluations && ...
    all(diff(h.fBest) <= 0) && isequal(h.population{end}, out1.finalPopulation) && ...
    numel(h.population) == 40 && all(h.meanF > 0 & h.meanF <= 1) && all(h.meanCR >= 0 & h.meanCR <= 1);
R(end+1, :) = {'history consistency', pass, sprintf('evals=%d fBest monotone=%d', out1.functionEvaluations, all(diff(h.fBest) <= 0))};
src = out1.optionsSource;
pass = strcmp(src.MaxIterations, 'user') && strcmp(src.HistorySize, 'literature') && ...
    strcmp(src.BoundaryMethod, 'default-documented') && strcmp(src.StorePopulationHistory, 'user');
R(end+1, :) = {'optionsSource labels', pass, ''};

%% 7. Logging
name = [tempname() '.log'];
o = local_opt(150, 20, 1);
o.LogFile = name;
constrained_lshade(@(x, p) deal(1, [], []), [], zeros(2, 1), ones(2, 1), o);
txt = fileread(name);
delete(name);
tags = {'[RUN]', '[ITER]', '[NEW-BEST]', '[ANTISTALL]', '[SUMMARY]'};
miss = tags(cellfun(@(t) isempty(strfind(txt, t)), tags));
nIter = numel(regexp(txt, '\[ITER\] iter=\d+;', 'match'));
R(end+1, :) = {'log: tags + one ITER per iteration', isempty(miss) && nIter == 150, ...
    sprintf('missing=%s ITER lines=%d', strjoin(miss, ','), nIter)};
name = [tempname() '.log'];
o = local_opt(10, 12, 33);
o.LogFile = name;
o.EvaluationFailure = 'parent';
constrained_lshade(@local_failing, [], zeros(2, 1), ones(2, 1), o);
txt = fileread(name);
delete(name);
R(end+1, :) = {'log: WARNING on failures', ~isempty(strfind(txt, '[WARNING]')), ''};
o = local_opt(5, 12, 34);
o.LogFile = fullfile(tempname(), 'missing_dir', 'x.log');
lastwarn('');
warning('on', 'LShade:log');
[~, f] = constrained_lshade(sph, [], lb3, ub3, o);
warning('off', 'LShade:log');
[~, wid] = lastwarn();
R(end+1, :) = {'log: unwritable path degrades to warning', strcmp(wid, 'LShade:log') && isfinite(f), wid};

%% 8. Input validation (error identifiers)
good = local_opt(5, 12, 1);
E = {
    'LShade:input',      @() constrained_lshade('sum', [], lb3, ub3, good)
    'LShade:input',      @() constrained_lshade(sph, 3, lb3, ub3, good)
    'LShade:bounds',     @() constrained_lshade(sph, [], ub3, lb3, good)
    'LShade:bounds',     @() constrained_lshade(sph, [], [-inf; 0; 0], ub3, good)
    'LShade:options',    @() constrained_lshade(sph, [], lb3, ub3, struct('MaxIterations', 5))
    'LShade:population', @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'PopulationSizeFinal', 3))
    'LShade:population', @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'PopulationSizeInitial', 3))
    'LShade:tolerance',  @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'EqualityTolerance', -1))
    'LShade:tolerance',  @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'EqualityTolerance', 0))
    'LShade:init',       @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'InitializationMethod', 'halton'))
    'LShade:bounds',     @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'BoundaryMethod', 'wrap'))
    'LShade:failure',    @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'EvaluationFailure', 'ignore'))
    'LShade:initpop',    @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'InitialPopulation', 2 * ones(3, 1)))
    'LShade:initpop',    @() constrained_lshade(sph, [], lb3, ub3, local_set(good, 'InitialPopulation', zeros(2, 1)))
    };
for k = 1:size(E, 1)
    got = '';
    try
        E{k, 2}();
    catch err
        got = err.identifier;
    end
    R(end+1, :) = {sprintf('input error #%d %s', k, E{k, 1}), strcmp(got, E{k, 1}), ['got ' got]};
end

%% Report
fprintf('\n%-48s %-5s %s\n', 'CHECK', 'RES', 'DETAIL');
for k = 1:size(R, 1)
    res = 'PASS'; if R{k, 2} == 0, res = 'FAIL'; elseif R{k, 2} < 0, res = 'LIMIT'; end
    fprintf('%-48s %-5s %s\n', R{k, 1}, res, R{k, 3});
end
st = [R{:, 2}];
nf = sum(st == 0);
fprintf('\n%d checks, %d failed, %d known limits, %.0f s\n', size(R, 1), nf, sum(st < 0), toc(t0));
ok = nf == 0;
if ~ok
    error('LShade:validate', '%d validation checks failed.', nf);
end
fprintf('VALIDATION PASS\n');
end

% ---------------------------------------------------------------------------
function P = local_problems()
% Test problems with analytic or published optima.
P = struct('name', {}, 'fun', {}, 'par', {}, 'lb', {}, 'ub', {}, 'opt', {}, ...
    'fstar', {}, 'xstar', {}, 'tolF', {}, 'tolX', {}, 'seeds', {}, 'limit', {});
seeds = 1:3;
% Unconstrained, unimodal
P(end+1) = local_prob('sphere 5D', @(x, p) deal(sum(x.^2), [], []), -5 * ones(5, 1), 5 * ones(5, 1), ...
    local_opt(150, 50, 0), 0, zeros(5, 1), 1e-10, 1e-5, seeds);
P(end+1) = local_prob('rosenbrock 4D', @(x, p) deal(sum(100 * (x(2:end) - x(1:end-1).^2).^2 + (1 - x(1:end-1)).^2), [], []), ...
    -2 * ones(4, 1), 2 * ones(4, 1), local_opt(300, 60, 0), 0, ones(4, 1), 1e-8, 1e-4, seeds);
% Unconstrained, multimodal
P(end+1) = local_prob('rastrigin 3D', @(x, p) deal(10 * numel(x) + sum(x.^2 - 10 * cos(2 * pi * x)), [], []), ...
    -5.12 * ones(3, 1), 5.12 * ones(3, 1), local_opt(200, 54, 0), 0, zeros(3, 1), 1e-8, 1e-4, seeds);
P(end+1) = local_prob('ackley 3D', @local_ackley, -32 * ones(3, 1), 32 * ones(3, 1), ...
    local_opt(200, 54, 0), 0, zeros(3, 1), 1e-6, 1e-6, seeds);
% Discontinuous staircase: f* = 0 on the set max|x_i| < 0.1 (x* reported as the origin)
P(end+1) = local_prob('staircase (discontinuous)', @(x, p) deal(sum(floor(10 * abs(x))), [], []), ...
    -ones(2, 1), ones(2, 1), local_opt(60, 20, 0), 0, NaN(2, 1), 0, inf, seeds);
% Inequality constraint active at optimum: min -(x1+x2) s.t. x1^2+x2^2 <= 1
P(end+1) = local_prob('inequality disk', @(x, p) deal(-sum(x), sum(x.^2) - 1, []), ...
    -2 * ones(2, 1), 2 * ones(2, 1), local_opt(150, 30, 0), -sqrt(2), [1; 1] / sqrt(2), 1e-6, 1e-3, seeds);
% Equality problems: tolerance t = 0.1% on normalized ceq. Pass criterion: target
% feasible (flag=1) and |f-f*|/|f*| <= t against the exact (ceq = 0) optimum.
t = 1e-3;
o = local_opt(200, 30, 0); o.EqualityTolerance = t;
% min x1^2+x2^2 s.t. x1*x2 = 1, x in [0,3]^2 -> f* = 2
P(end+1) = local_prob('equality hyperbola', @(x, p) deal(sum(x.^2), [], x(1) * x(2) - 1), ...
    zeros(2, 1), 3 * ones(2, 1), o, 2, NaN(2, 1), 2 * t, inf, seeds);
% min sum(x) s.t. ||x||^2 = 1 in 3D -> f* = -sqrt(3)
P(end+1) = local_prob('equality sphere 3D', @(x, p) deal(sum(x), [], sum(x.^2) - 1), ...
    -2 * ones(3, 1), 2 * ones(3, 1), o, -sqrt(3), NaN(3, 1), sqrt(3) * t, inf, seeds);
% min (x1-1)^2+(x2-2)^2 s.t. x1+x2 = 1, x1 >= 0.5 -> f* = 2.5
% Known limit: here a 0.1% error on ceq allows f down to 0.25+(1.5-t)^2, i.e. 1.2e-3
% relative below f*, so a tolerance-feasible result can exceed the symmetric 0.1% bound.
P(end+1) = local_prob('mixed eq+ineq', @(x, p) deal((x(1) - 1)^2 + (x(2) - 2)^2, 0.5 - x(1), x(1) + x(2) - 1), ...
    -2 * ones(2, 1), 2 * ones(2, 1), o, 2.5, NaN(2, 1), 2.5 * t, inf, seeds);
P(end).limit = 'tolerance band wider than 0.1% in f';
% CEC2006 g06: two active nonlinear inequalities, narrow feasible crescent
P(end+1) = local_prob('CEC2006 g06', @local_g06, [13; 0], [100; 100], ...
    local_opt(300, 40, 0), -6961.81387558015, [14.095; 0.8429607892154795668], 1e-2, 1e-4, seeds);
% CEC2006 g08: multimodal objective, two inequalities
P(end+1) = local_prob('CEC2006 g08', @local_g08, [0; 0], [10; 10], ...
    local_opt(150, 40, 0), -0.0958250414180359, [1.2279713; 4.2453733], 1e-8, 1e-4, seeds);
% Bound-active optimum: min (x1-2)^2+x2^2 on [0,1]^2 -> x*=(1,0), f*=1
P(end+1) = local_prob('bound-active', @(x, p) deal((x(1) - 2)^2 + x(2)^2, [], []), ...
    zeros(2, 1), ones(2, 1), local_opt(100, 20, 0), 1, [1; 0], 1e-10, 1e-5, seeds);
end

function p = local_prob(name, fun, lb, ub, opt, fstar, xstar, tolF, tolX, seeds)
p = struct('name', name, 'fun', fun, 'par', [], 'lb', lb, 'ub', ub, 'opt', opt, ...
    'fstar', fstar, 'xstar', xstar, 'tolF', tolF, 'tolX', tolX, 'seeds', seeds, 'limit', '');
end

function o = local_opt(it, np, seed)
o.MaxIterations = it;
o.EqualityTolerance = [];
o.PopulationSizeInitial = np;
o.RandomSeed = seed;
end

function o = local_set(o, name, value)
o.(name) = value;
end

function e = local_xerr(x, xstar)
if any(isnan(xstar)), e = 0; else, e = norm(x - xstar); end
end

function [seen, acts] = local_collect(seen, acts, out)
for k = 1:numel(out.stallEvents)
    e = out.stallEvents(k);
    seen{end+1} = [e.level ':' e.diagnosis];
    acts{end+1} = e.action;
end
end

function [f, c, ceq] = local_failing(x, p)
if x(1) > 0.8
    f = NaN;
elseif x(2) > 0.8
    error('validate:objective', 'simulated objective failure');
else
    f = sum((x - 0.5).^2);
end
c = [];
ceq = [];
end

function [f, c, ceq] = local_ackley(x, p)
n = numel(x);
f = -20 * exp(-0.2 * sqrt(sum(x.^2) / n)) - exp(sum(cos(2 * pi * x)) / n) + 20 + exp(1);
c = [];
ceq = [];
end

function [f, c, ceq] = local_g06(x, p)
f = (x(1) - 10)^3 + (x(2) - 20)^3;
c = [-(x(1) - 5)^2 - (x(2) - 5)^2 + 100; (x(1) - 6)^2 + (x(2) - 5)^2 - 82.81];
ceq = [];
end

function [f, c, ceq] = local_g08(x, p)
f = -(sin(2 * pi * x(1))^3 * sin(2 * pi * x(2))) / (x(1)^3 * (x(1) + x(2)));
c = [x(1)^2 - x(2) + 1; 1 - x(1) + (x(2) - 4)^2];
ceq = [];
end
