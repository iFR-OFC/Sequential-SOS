function plotPerformanceProfiles_restoration(seqMethodStructs, solverNames, maxSolveTime, probNames)

fprintf('-----------------------------------------------------------------------------------------------------\n')
fprintf('-------------------------------------- Benchmark Evalaution -----------------------------------------\n')
fprintf('-----------------------------------------------------------------------------------------------------\n')
fprintf('\n')

n_p = numel(seqMethodStructs{1});

if nargin < 4
    probNames = arrayfun(@(p) sprintf('Problem %d', p), (1:n_p).', 'UniformOutput', false);
end

n_s = numel(solverNames);

t_ps = zeros(n_p, n_s);
for p = 1:n_p
    for s = 1:numel(seqMethodStructs)
        solStruct_seq = seqMethodStructs{s}{p};
        t_ps(p, s) = solStruct_seq.stats.total_solve_time;
    end
end

solved_ps = false(n_p, n_s);
for p = 1:n_p
    for s = 1:numel(seqMethodStructs)
        solStruct_seq = seqMethodStructs{s}{p};
        solved_ps(p, s) = strcmp(solStruct_seq.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS');
    end
end

keep_p = any(solved_ps, 2);

keep_cost = true(n_p, 1);
for p = 1:n_p
    if ~keep_p(p)
        continue
    end
    f_star = nan(n_s, 1);
    for s = 1:numel(seqMethodStructs)
        if solved_ps(p, s)
            solStruct_seq = seqMethodStructs{s}{p};
            f_star(s) = solStruct_seq.stats.single_iterations{end}.cost;
        end
    end
    f_star_max = max(f_star, [], 'omitnan');
    f_star_min = min(f_star, [], 'omitnan');
    if (f_star_max - f_star_min) / (1 + max(abs(f_star_min), abs(f_star_max))) > 1e-1
        keep_cost(p) = false;
    end
end

keep_p = keep_p & keep_cost;

fprintf('Benchmark selection for the performance profile (%d of %d considered) \n', nnz(keep_p), n_p)

for p = 1:n_p
    if ~any(solved_ps(p, :))
        fprintf('  sorted out: %s (infeasible for all solvers)\n', probNames{p})
    elseif ~keep_p(p)
        fprintf('  sorted out: %s (diverging local costs, Eq. 38)\n', probNames{p})
    else
        fprintf('  considered: %s\n', probNames{p})
    end
end
fprintf('\n')

t_ps(~keep_p, :)      = [];
solved_ps(~keep_p, :) = [];

n_p = size(t_ps, 1);

solverColors = lines(n_s);

k_shift = 1;

t_capped             = min(t_ps, maxSolveTime);
t_capped(~solved_ps) = maxSolveTime;

g_s       = exp(mean(log(t_capped), 1));
g_shift_s = exp(mean(log(t_capped + k_shift), 1)) - k_shift;

r_s = g_shift_s / min(g_shift_s);

failrate_s = 100 * sum(~solved_ps, 1) / n_p;

fprintf('-----------------------------------------------------------------------------------------------------\n')
fprintf('\n')
fprintf('Geometric mean (shift k = %g, time cap %g s):\n', k_shift, maxSolveTime)
fprintf('\n')
for s = 1:n_s
    fprintf('  %-27s: g_s = %8.2f s, shifted g_s = %8.2f s, normalized score r_s = %5.2f, failure rate = %5.1f %%\n', ...
        solverNames{s}, g_s(s), g_shift_s(s), r_s(s), failrate_s(s))
end
fprintf('-----------------------------------------------------------------------------------------------------\n')
fprintf('\n')

t_valid             = t_ps;
t_valid(~solved_ps) = Inf;

u_ps = t_valid ./ min(t_valid, [], 2);

tau   = 10.^(0:0.01:3);
f_s_r = perf_profile_cdf(u_ps, tau);

min_time = 10^floor(log10(min(t_ps(solved_ps))));
max_time = 10^ceil(log10(max(t_ps(solved_ps))));

for s = 1:n_s
    t_s = sort(t_ps(solved_ps(:, s), s));
    y_s = (1:numel(t_s)).' / n_p;
    if isempty(t_s)
        t_prof_s{s} = [min_time, max_time];
        y_prof_s{s} = [0, 0];
    else
        t_prof_s{s} = [min_time; t_s; max_time];
        y_prof_s{s} = [0; y_s; y_s(end)];
    end
end

figure('Name', 'Performance Profiles (feasibility restoration sensitivity)')
tiledlayout(1,2)
ax_r = nexttile;
for s = 1:n_s
    semilogx(ax_r, tau, f_s_r(:, s), 'LineWidth', 2, 'Color', solverColors(s, :)), hold(ax_r, 'on')
end
grid(ax_r, 'on'), grid(ax_r, 'minor')
xlim(ax_r, [1, 100]), ylim(ax_r, [0, 1])
xticks(ax_r, [1, 10, 100])
yticks(ax_r, 0:0.2:1)
xlabel(ax_r, 'performance ratio $\tau$')
ylabel(ax_r, 'ratio of problems solved')
title(ax_r, 'Performance ratio')
legend(ax_r, solverNames, 'Location', 'southeast')

ax_a = nexttile;
for s = 1:n_s
    semilogx(ax_a, t_prof_s{s}, y_prof_s{s}, 'LineWidth', 2, 'Color', solverColors(s, :)), hold(ax_a, 'on')
end
grid(ax_a, 'on'), grid(ax_a, 'minor')
xlim(ax_a, [min_time, max_time]), ylim(ax_a, [0, 1])
xticks(ax_a, 10.^(log10(min_time):log10(max_time)))
yticks(ax_a, 0:0.2:1)
xlabel(ax_a, 'solve time $t$ [s]')
ylabel(ax_a, 'fraction of problems solved within $t$')
title(ax_a, 'Solution time profile')
legend(ax_a, solverNames, 'Location', 'southeast')

fprintf('Detailed results in tabular form:\n')
fprintf('\n')

end
