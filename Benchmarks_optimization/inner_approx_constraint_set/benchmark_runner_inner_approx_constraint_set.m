%% ***********************************************************************
%
%  Inner Approximation of Constraint Set Benchmark Runner
%
%
%   SOS Problem for Inner Approximation of the Constraint Set
%
%   min      average of h over samples
%   h,s
%
%   s.j.    s_i        is SOS
%           s_i*(h-beta) - g_i is SOS
%
%   h    - Inner approximation function
%   s_i  - SOS multipliers (one per constraint)
%   g_i  - Constraint set functions (box + obstacles)
%
%
%  Overview
%
%  This benchmark varies the number of constraints, polynomials degrees
%  only to generate different runs.
%
%
%  License: GNU GENERAL PUBLIC LICENSE Version 3
%
% ***********************************************************************
set(groot, ...
    'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', ...
    'defaultLegendInterpreter', 'latex');

close all
clear
clc

% set MATLAB threads to 1
maxNumCompThreads(1);


date_of_benchmark = string(datetime("today","Format","dd-MMM-yyyy"));
name_of_benchmark = 'inner_approx_constraint_set_benchmark';

% get versions
matlabVersion = version;
casadiVersion = casadi.CasadiMeta.version;


% add the problem specific folders and the shared helper functions
runnerDir = pwd;
addPaths  = { ...
    fullfile(runnerDir,'constraint_set/'), ...
    fullfile(runnerDir,'../..','helperFunctions')};

for ii = 1:numel(addPaths)
    addpath(addPaths{ii})
end

% enable plotting of convergence for each run
enable_plot_convergence  = true;

% enable runs with second hessian estimation method
enable_second_sequential = false;

% Hessian estimation methods of the sequential solver to compare
hess_est_method_1 = 'regularization_frobenius'; % our default
hess_est_method_2 = 'regularization_levenberg'; % 'damped_bfgs', 'regularization_levenberg', 'regularization_mirror', 'regularization_frobenius'

% common options shared by the methods
commonOpts.maxiter          = 500;
commonOpts.tolerance_opt    = 1e-4;
commonOpts.eps_cost         = 1e-6;
commonOpts.small_prog_count = 10;
commonOpts.maxSolveTime     = 3600;
commonOpts.almost_opt_count = 10;
commonOpts.solver           = 'mosek'; % 'clarabel', 'scs'
commonOpts.miniter          = 5;
commonOpts.penlab.representation = 'implicit';
commonOpts.penlab.outlev    = 2; % 2 mean full display output

% SDP solver settings
if strcmpi(commonOpts.solver,'mosek')

    commonOpts.sdp_solver_opts.mosek_param = struct('MSK_IPAR_NUM_THREADS',1);
    commonOpts.sdp_solver_opts.mosek_echo = 0;

elseif strcmpi(commonOpts.solver,'clarabel')

    commonOpts.sdp_solver_opts.direct_solve_method =  'FAER';
    commonOpts.sdp_solver_opts.verbose             = 0;

elseif strcmpi(commonOpts.solver,'scs')

    commonOpts.sdp_solver_opts.dense               = 1;
    commonOpts.sdp_solver_opts.verbose             = 0;

end

% variable names of the results table and size table
[tableVariableNames, sizeTableVariableNames] = getBenchmarkTableNames(enable_second_sequential, hess_est_method_2);

% initialize the cell array that accumulates one row per run of the
% results table
tableRows = cell(0, numel(tableVariableNames));
sizeTableRows = cell(0, numel(sizeTableVariableNames));

% initialize the cell arrays of stored runs (one entry per run)
seqSolverStructs_regularization = {};
seqSolverStructs_hessApprox2    = {};
cdSolverStructs                 = {};
penSolverStructs                = {};
probNames                       = {};


total_benchmark_time_start = tic;

%% Constraint set estimation

nx   = {2, 2, 2, 2,  4, 4,4, 4,  6,6,6,6,  2, 2, 2, 2};
nObs = {5, 10, 20 20, 5, 10, 20 20,   5, 10, 20 20,  5, 10, 20 20};
degh = {1:2, 1:2, 1:2, 1:2,  1:2, 1:2, 1:2, 1:2,1:2, 1:2, 1:2, 1:2,  1:4, 1:4, 1:4, 1:4};


for kk = 1:numel(nx)

    % generate problem structure (constraint set, polynomial dec. variables)
    probStruct_PlanarSafeSet = generate_prob_struct_inner_approx_constraint_set(nx{kk}, ...
                                                                                nObs{kk}, ...
                                                                                degh{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('Inner Approximation of Constraint Set Benchmark for %s Instance %d of %d. \n', probStruct_PlanarSafeSet.Name, kk, numel(nx))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_inner_approx_constraint_set(probStruct_PlanarSafeSet);

    % solve PlanarSafeSet example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_PlanarSafeSet_regularization = benchmark_fun_sq_inner_approx_constraint_set(probStruct_PlanarSafeSet, ...
                                                               commonOpts, ...
                                                               x0, ...
                                                               hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_PlanarSafeSet_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_PlanarSafeSet_regularization                 = evalSequential(solStruct_seq_PlanarSafeSet_regularization);
    evalSequentialStruct_PlanarSafeSet_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_PlanarSafeSet_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_PlanarSafeSet_hessApprox2 = benchmark_fun_sq_inner_approx_constraint_set(probStruct_PlanarSafeSet, ...
                                                                commonOpts, ...
                                                                x0, ...
                                                                hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_PlanarSafeSet_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_PlanarSafeSet_hessApprox2                 = evalSequential(solStruct_seq_PlanarSafeSet_hessApprox2);
        evalSequentialStruct_PlanarSafeSet_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_PlanarSafeSet_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_PlanarSafeSet_hessApprox2 = [];
        solStruct_seq_PlanarSafeSet_hessApprox2        = [];
    end

    % solve PlanarSafeSet example using custom coordinate-descent
    solStruct_CD_PlanarSafeSet = benchmark_fun_cd_inner_approx_constraint_set(probStruct_PlanarSafeSet, ...
                                              commonOpts, ...
                                              x0);

    cdSolverStructs{end+1} = solStruct_CD_PlanarSafeSet;

    solStruct_PEN_PlanarSafeSet = benchmark_fun_pen_inner_approx_constraint_set(probStruct_PlanarSafeSet, ...
                                             commonOpts, ...
                                               x0);

    penSolverStructs{end+1} = solStruct_PEN_PlanarSafeSet;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_PlanarSafeSet.Name, kk, numel(nx), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_PlanarSafeSet, ...
                                solStruct_CD_PlanarSafeSet, ...
                                solStruct_seq_PlanarSafeSet_regularization, ...
                                solStruct_seq_PlanarSafeSet_hessApprox2, ...
                                solStruct_PEN_PlanarSafeSet, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_PlanarSafeSet_regularization,...
                            evalSequentialStruct_PlanarSafeSet_hessApprox2,...
                            solStruct_CD_PlanarSafeSet)
    end

end % end of for-loop for constraint set approximation benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))



total_benchmark_time = toc(total_benchmark_time_start);
total_benchmark_time_h = total_benchmark_time/3600;

fprintf('Total benchmark time: %f second\n', total_benchmark_time);
fprintf('Total benchmark time: %f minutes\n', total_benchmark_time/60);
fprintf('Total benchmark time: %f hours\n', total_benchmark_time_h);

%% Store benchmark data

fprintf('\n')
fprintf('Store benchmark data in .mat file\n')
fprintf('\n')

save([name_of_benchmark '_' commonOpts.solver '.mat'],...         % name of .mat files
     "name_of_benchmark",...
         "total_benchmark_time_h",...
     'casadiVersion',...                    % store the used casadi version
     'date_of_benchmark',...                % date when the benchmark was generated
     'matlabVersion',...                    % store the matlab version
     'probNames',...                        % names for each run
     'cdSolverStructs',...                  % struct containing stats and solution for CD
     'penSolverStructs',...                 % struct containing stats and solution for PENLAB
     'seqSolverStructs_hessApprox2',...     % struct containing stats and solution for the sequential with alternative hessian estimation
     'seqSolverStructs_regularization',...  % struct containing stats and solution for the sequential with default hessian estimation
     'commonOpts',...                       % shared options
     'enable_second_sequential', ...        % flag to enable second sequential run with alternative hessian approx
     'enable_plot_convergence', ...         % flag to enable plot of convergence
     'hess_est_method_1', ...               % default hessian estimation method (needed as string for plotting)
     'hess_est_method_2', ...               % second hessian estimation method
     'tableRows', ...                       % table with result
     'tableVariableNames', ...              % column names for table
     'sizeTableRows', ...                   % table with size info
     'sizeTableVariableNames')              % column names for size table

fprintf('\n')

%% Performance Profile (Dolan & More, Math. Program. 91, 2002)


fprintf('Evaluate benchmark ... \n')
fprintf('\n')
% sequential runs stored per Hessian estimation method (cf. hess_est_method)
seqMethodStructs = {seqSolverStructs_regularization};
seqMethodNames   = {hess_est_method_1};
if enable_second_sequential
    seqMethodStructs{end+1} = seqSolverStructs_hessApprox2;
    seqMethodNames{end+1}   = hess_est_method_2;
end

% solver names: one sequential solver per Hessian estimation method plus penlab and coordinate descent
solverNames = cell(1, numel(seqMethodNames) + 2);
for s = 1:numel(seqMethodNames)
    solverNames{s} = ['Sequential (' seqMethodNames{s} ', ' commonOpts.solver ')'];
end
solverNames{numel(seqMethodNames)+1} = ['PENLAB'];
solverNames{end} = ['Coordinate-descent',' (' commonOpts.solver ')'];

% evaluate the stored test data: shifted geometric means and the
% performance profile plots (legend labels passed as inputs)
plotPerformanceProfiles(seqMethodStructs, ...
                        cdSolverStructs, ...
                        solverNames, ...
                        commonOpts.maxSolveTime, ...
                        probNames, ...
                        penSolverStructs)


% final results table accumulated over all runs and all problems
resultsTable = cell2table(tableRows,'VariableNames',tableVariableNames);
disp(resultsTable)

% final size table accumulated over all runs and all problems
sizeTable = cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames);
disp(sizeTable)


% remove the added folders from the path again now that the benchmarks
% are done (exactly the folders added at the top of this script)
for ii = 1:numel(addPaths)
    rmpath(addPaths{ii})
end
