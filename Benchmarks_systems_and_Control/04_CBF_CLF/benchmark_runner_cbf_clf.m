%% ***********************************************************************
%
%  CBF-CLF Benchmark Runner
%
%
%   SOS Problem for CBF-CLF
%
%   min      ||g - (h-β)||
%   V,h,s,κ,β 
%
%   s.j.    s_i                            is SOS
%           V  - ϵ(x)                      is SOS
%           β  - ϵ                         is SOS
%           s1(h-β) - g                    is SOS
%           s2(h-β) - ∇hf(x,κ) - γ_W(h-β)  is SOS
%           s3(h-β) + κ - u_min            is SOS
%           s4(h-β) + u_max - κ            is SOS
%           s5(h-β) - ∇Vf(x,κ) - γ_V V     is SOS
%
%   V    - Control Lyapunov function
%   h    - Control barrier function
%   s_i  - SOS multipliers
%   κ    - Control law
%   β    - Level set
%   γ_V, γ_W - Dissipation rates
%   ϵ(x) - Small term
%   g    - Safe set/desired operating region
%   u_min, u_max - Control bounds
%  
%
%  Overview
%  
%  Benchmark 1: VDP
%  Benchmark 2: Power-Converter
%  Benchmark 3: VDP_coupled
%  Benchmark 4: Aircraft_affine
%  Benchmark 5: Satellite
%  Benchmark 6: Spacecraft_orbit
%
%
%  License: GNU GENERAL PUBLIC LICENSE Version 3
%
%% ***********************************************************************

set(groot, ...
    'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', ...
    'defaultLegendInterpreter', 'latex');

close all
clear
clc


maxNumCompThreads(1);

date_of_benchmark = string(datetime("today","Format","dd-MMM-yyyy"));
name_of_benchmark = 'CBF_CLF_benchmark';

% get versions
matlabVersion = version;
casadiVersion = casadi.CasadiMeta.version;

% add the problem specific folders and the shared helper functions
runnerDir = pwd;

addPaths  = { ...
    fullfile(runnerDir,'satellite_cbf_clf'), ...
    fullfile(runnerDir,'spacecraft_orbit_cbf_clf'), ...
    fullfile(runnerDir,'vdp_cbf_clf'), ...
    fullfile(runnerDir,'power_conv_cbf_clf'), ...
    fullfile(runnerDir,'vdp_coupled_cbf_clf'), ...
   fullfile(runnerDir,'aircraft_affine_cbf_clf'), ...
    fullfile(runnerDir,'../..','helperFunctions')};

for ii = 1:numel(addPaths)
    addpath(addPaths{ii})
end

% enable plotting of convergence for each run
enable_plot_convergence  = true;
enable_second_sequential = true;

% Hessian estimation methods of the sequential solver to compare
hess_est_method_1 = 'regularization_frobenius'; % our default (see also sequentialCommon.m)
hess_est_method_2 = 'regularization_levenberg';              % 'damped_bfgs', 'regularization_levenberg', 'regularization_mirror', 'regularization_frobenius'

% common options shared by the methods
commonOpts.maxiter       = 500;
commonOpts.tolerance_opt = 1e-4;
commonOpts.eps_cost      = 1e-6;
commonOpts.small_prog_count = 10;
commonOpts.maxSolveTime  = 3600;
commonOpts.almost_opt_count = 10;
commonOpts.solver        = 'mosek';
commonOpts.miniter       = 5; % minimum iterations before an aborted CD run still counts as successful
commonOpts.penlab.representation = 'implicit';
commonOpts.penlab.outlev    = 2; % 2 mean full display output

% MOSEK settings

if strcmpi(commonOpts.solver,'mosek')
    commonOpts.sdp_solver_opts.mosek_param = struct( 'MSK_IPAR_NUM_THREADS', 1);
    commonOpts.sdp_solver_opts.mosek_echo  = 0;

elseif strcmpi(commonOpts.solver,'clarabel')
    commonOpts.sdp_solver_opts.direct_solve_method =  'FAER';
    commonOpts.sdp_solver_opts.verbose             = 0;
elseif strcmpi(commonOpts.solver,'scs')
    commonOpts.sdp_solver_opts.dense               = 1;
    commonOpts.sdp_solver_opts.verbose             = 0;
end

commonOpts.grambasis_reduction= 'none';%'newton-polytope';"zero-diagonal";'none'; 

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
probNames                       = {}; % problem name per run (for the evaluation output)

total_benchmark_time_start = tic;


%% VDP

% define the problem instances based on different polynomial degrees
degV = {2,   2, 2, 2:4};
degH = {2, 2:4, 2, 2:4};
degK = {1, 1, 1:2,  1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_VDP = generate_prob_struct_vdp_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Benchmark for %s Instance %d of %d. \n', probStruct_VDP.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_vdp_cbf_clf(probStruct_VDP);

    % solve VDP example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_VDP_regularization = benchmark_fun_sq_cbf_clf(probStruct_VDP, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_VDP_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_VDP_regularization                 = evalSequential(solStruct_seq_VDP_regularization);
    evalSequentialStruct_VDP_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_VDP_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_VDP_hessApprox2 = benchmark_fun_sq_cbf_clf(probStruct_VDP, ...
                                                                         commonOpts, ...
                                                                         x0, ...
                                                                         hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_VDP_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_VDP_hessApprox2                 = evalSequential(solStruct_seq_VDP_hessApprox2);
        evalSequentialStruct_VDP_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_VDP_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_VDP_hessApprox2 = [];
        solStruct_seq_VDP_hessApprox2        = [];
    end

    % solve VDP example using custom coordinate-descent
    solStruct_CD_VDP = benchmark_fun_cd_cbf_clf(probStruct_VDP, ...
                                                 commonOpts, ...
                                                 x0);

    cdSolverStructs{end+1} = solStruct_CD_VDP;

    solStruct_PEN_VDP = benchmark_fun_pen_cbf_clf(probStruct_VDP, ...
                                                   commonOpts, ...
                                                   x0);

    penSolverStructs{end+1} = solStruct_PEN_VDP;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_VDP.Name, kk, numel(degV), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_VDP, ...
                                solStruct_CD_VDP, ...
                                solStruct_seq_VDP_regularization, ...
                                solStruct_seq_VDP_hessApprox2, ...
                                solStruct_PEN_VDP, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_VDP_regularization,...
                            evalSequentialStruct_VDP_hessApprox2,...
                            solStruct_CD_VDP)
    end
end % end of for-loop for VDP benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))

%% Power-Converter

% define the problem instances based on different polynomial degrees
degV = {2,   2, 2, 2:4};
degH = {2, 2:4, 2, 2:4};
degK = {1, 1, 1:2,  1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_PowerConv = generate_prob_struct_power_conv_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Benchmark for %s Instance %d of %d. \n', probStruct_PowerConv.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_power_conv_cbf_clf(probStruct_PowerConv);

    % solve PowerConv example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_PowerConv_regularization = benchmark_fun_sq_cbf_clf(probStruct_PowerConv, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_PowerConv_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_PowerConv_regularization                 = evalSequential(solStruct_seq_PowerConv_regularization);
    evalSequentialStruct_PowerConv_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_PowerConv_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_PowerConv_hessApprox2 = benchmark_fun_sq_cbf_clf(probStruct_PowerConv, ...
                                                                         commonOpts, ...
                                                                         x0, ...
                                                                         hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_PowerConv_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_PowerConv_hessApprox2                 = evalSequential(solStruct_seq_PowerConv_hessApprox2);
        evalSequentialStruct_PowerConv_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_PowerConv_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_PowerConv_hessApprox2 = [];
        solStruct_seq_PowerConv_hessApprox2        = [];
    end

    % solve PowerConv example using custom coordinate-descent
    solStruct_CD_PowerConv = benchmark_fun_cd_cbf_clf(probStruct_PowerConv, ...
                                                       commonOpts, ...
                                                       x0);

    cdSolverStructs{end+1} = solStruct_CD_PowerConv;

    solStruct_PEN_PowerConv = benchmark_fun_pen_cbf_clf(probStruct_PowerConv, ...
                                                         commonOpts, ...
                                                         x0);

    penSolverStructs{end+1} = solStruct_PEN_PowerConv;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_PowerConv.Name, kk, numel(degV), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_PowerConv, ...
                                solStruct_CD_PowerConv, ...
                                solStruct_seq_PowerConv_regularization, ...
                                solStruct_seq_PowerConv_hessApprox2, ...
                                solStruct_PEN_PowerConv, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_PowerConv_regularization,...
                            evalSequentialStruct_PowerConv_hessApprox2,...
                            solStruct_CD_PowerConv)
    end
end % end of for-loop for Power-Converter benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))

%% VDP_coupled

% define the problem instances based on different polynomial degrees
degV = {2,   2, 2, 2:4};
degH = {2, 2:4, 2, 2:4};
degK = {1, 1, 1:2,  1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_VDP_coupled = generate_prob_struct_vdp_coupled_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Benchmark for %s Instance %d of %d. \n', probStruct_VDP_coupled.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_vdp_coupled_cbf_clf(probStruct_VDP_coupled);

    % solve VDP_coupled example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_VDP_coupled_regularization = benchmark_fun_sq_cbf_clf(probStruct_VDP_coupled, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_VDP_coupled_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_VDP_coupled_regularization                 = evalSequential(solStruct_seq_VDP_coupled_regularization);
    evalSequentialStruct_VDP_coupled_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_VDP_coupled_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_VDP_coupled_hessApprox2 = benchmark_fun_sq_cbf_clf(probStruct_VDP_coupled, ...
                                                                         commonOpts, ...
                                                                         x0, ...
                                                                         hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_VDP_coupled_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_VDP_coupled_hessApprox2                 = evalSequential(solStruct_seq_VDP_coupled_hessApprox2);
        evalSequentialStruct_VDP_coupled_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_VDP_coupled_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_VDP_coupled_hessApprox2 = [];
        solStruct_seq_VDP_coupled_hessApprox2        = [];
    end

    % solve VDP_coupled example using custom coordinate-descent
    solStruct_CD_VDP_coupled = benchmark_fun_cd_cbf_clf(probStruct_VDP_coupled, ...
                                                         commonOpts, ...
                                                         x0);

    cdSolverStructs{end+1} = solStruct_CD_VDP_coupled;

    solStruct_PEN_VDP_coupled = benchmark_fun_pen_cbf_clf(probStruct_VDP_coupled, ...
                                                           commonOpts, ...
                                                           x0);

    penSolverStructs{end+1} = solStruct_PEN_VDP_coupled;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_VDP_coupled.Name, kk, numel(degV), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_VDP_coupled, ...
                                solStruct_CD_VDP_coupled, ...
                                solStruct_seq_VDP_coupled_regularization, ...
                                solStruct_seq_VDP_coupled_hessApprox2, ...
                                solStruct_PEN_VDP_coupled, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_VDP_coupled_regularization,...
                            evalSequentialStruct_VDP_coupled_hessApprox2,...
                            solStruct_CD_VDP_coupled)
    end
end % end of for-loop for VDP_coupled benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))


%% Aircraft_affine

% define the problem instances based on different polynomial degrees
degV = {2,   2, 2, 2:4};
degH = {2, 2:4, 2, 2:4};
degK = {1, 1, 1:2,  1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_Aircraft_affine = generate_prob_struct_aircraft_affine_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Benchmark for %s Instance %d of %d. \n', probStruct_Aircraft_affine.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_aircraft_affine_cbf_clf(probStruct_Aircraft_affine);

    % solve Aircraft_affine example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_Aircraft_affine_regularization = benchmark_fun_sq_cbf_clf(probStruct_Aircraft_affine, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_Aircraft_affine_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_Aircraft_affine_regularization                 = evalSequential(solStruct_seq_Aircraft_affine_regularization);
    evalSequentialStruct_Aircraft_affine_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_Aircraft_affine_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_Aircraft_affine_hessApprox2 = benchmark_fun_sq_cbf_clf(probStruct_Aircraft_affine, ...
                                                                         commonOpts, ...
                                                                         x0, ...
                                                                         hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_Aircraft_affine_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_Aircraft_affine_hessApprox2                 = evalSequential(solStruct_seq_Aircraft_affine_hessApprox2);
        evalSequentialStruct_Aircraft_affine_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_Aircraft_affine_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_Aircraft_affine_hessApprox2 = [];
        solStruct_seq_Aircraft_affine_hessApprox2        = [];
    end

    % solve Aircraft_affine example using custom coordinate-descent
    solStruct_CD_Aircraft_affine = benchmark_fun_cd_cbf_clf(probStruct_Aircraft_affine, ...
                                                             commonOpts, ...
                                                             x0);

    cdSolverStructs{end+1} = solStruct_CD_Aircraft_affine;

    solStruct_PEN_Aircraft_affine = benchmark_fun_pen_cbf_clf(probStruct_Aircraft_affine, ...
                                                               commonOpts, ...
                                                               x0);

    penSolverStructs{end+1} = solStruct_PEN_Aircraft_affine;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_Aircraft_affine.Name, kk, numel(degV), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_Aircraft_affine, ...
                                solStruct_CD_Aircraft_affine, ...
                                solStruct_seq_Aircraft_affine_regularization, ...
                                solStruct_seq_Aircraft_affine_hessApprox2, ...
                                solStruct_PEN_Aircraft_affine, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_Aircraft_affine_regularization,...
                            evalSequentialStruct_Aircraft_affine_hessApprox2,...
                            solStruct_CD_Aircraft_affine)
    end
end % end of for-loop for Aircraft_affine benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))


%% Satellite

% define the problem instances based on different polynomial degrees
degV = {2,2,2:4};
degH = {2,2:4,2};
degK = {1,1:2,1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_Satellite = generate_prob_struct_satellite_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Benchmark for %s Instance %d of %d. \n', probStruct_Satellite.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_satellite_cbf_clf(probStruct_Satellite);

    % solve Satellite example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_Satellite_regularization = benchmark_fun_sq_cbf_clf(probStruct_Satellite, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_Satellite_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_Satellite_regularization                 = evalSequential(solStruct_seq_Satellite_regularization);
    evalSequentialStruct_Satellite_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_Satellite_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_Satellite_hessApprox2 = benchmark_fun_sq_cbf_clf(probStruct_Satellite, ...
                                                                         commonOpts, ...
                                                                         x0, ...
                                                                         hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_Satellite_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_Satellite_hessApprox2                 = evalSequential(solStruct_seq_Satellite_hessApprox2);
        evalSequentialStruct_Satellite_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_Satellite_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_Satellite_hessApprox2 = [];
        solStruct_seq_Satellite_hessApprox2        = [];
    end

    % solve Satellite example using custom coordinate-descent
    solStruct_CD_Satellite = benchmark_fun_cd_cbf_clf(probStruct_Satellite, ...
                                                       commonOpts, ...
                                                       x0);

    cdSolverStructs{end+1} = solStruct_CD_Satellite;

    solStruct_PEN_Satellite = benchmark_fun_pen_cbf_clf(probStruct_Satellite, ...
                                                         commonOpts, ...
                                                         x0);

    penSolverStructs{end+1} = solStruct_PEN_Satellite;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_Satellite.Name, kk, numel(degV), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_Satellite, ...
                                solStruct_CD_Satellite, ...
                                solStruct_seq_Satellite_regularization, ...
                                solStruct_seq_Satellite_hessApprox2, ...
                                solStruct_PEN_Satellite, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_Satellite_regularization,...
                            evalSequentialStruct_Satellite_hessApprox2,...
                            solStruct_CD_Satellite)
    end
end % end of for-loop for Satellite benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))


%% Spacecraft_orbit

% define the problem instances based on different polynomial degrees
degV = {2,2,2:4};
degH = {2,2:4,2};
degK = {1,1:2,1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_Spacecraft_orbit = generate_prob_struct_spacecraft_orbit_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Benchmark for %s Instance %d of %d. \n', probStruct_Spacecraft_orbit.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % generate an initial guess
    x0 = generate_init_guess_spacecraft_orbit_cbf_clf(probStruct_Spacecraft_orbit);

    % solve Spacecraft_orbit example using sequential SOS
    hess_est_method = hess_est_method_1;
    solStruct_seq_Spacecraft_orbit_regularization = benchmark_fun_sq_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

    % store in struct
    seqSolverStructs_regularization{end+1} = solStruct_seq_Spacecraft_orbit_regularization;

    % extract size and timing statistic from sequential and add some meta
    % data for plotting
    evalSequentialStruct_Spacecraft_orbit_regularization                 = evalSequential(solStruct_seq_Spacecraft_orbit_regularization);
    evalSequentialStruct_Spacecraft_orbit_regularization.hess_est_method = hess_est_method_1;
    evalSequentialStruct_Spacecraft_orbit_regularization.probNumber      = kk;

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % if enabled compute with second hessian estimation method
    if enable_second_sequential

        solStruct_seq_Spacecraft_orbit_hessApprox2 = benchmark_fun_sq_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                                         commonOpts, ...
                                                                         x0, ...
                                                                         hess_est_method_2);

        % store in struct
        seqSolverStructs_hessApprox2{end+1} = solStruct_seq_Spacecraft_orbit_hessApprox2;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        % extract size and timing statistic from sequential
        evalSequentialStruct_Spacecraft_orbit_hessApprox2                 = evalSequential(solStruct_seq_Spacecraft_orbit_hessApprox2);
        evalSequentialStruct_Spacecraft_orbit_hessApprox2.hess_est_method = hess_est_method_2;
        evalSequentialStruct_Spacecraft_orbit_hessApprox2.probNumber      = kk;
    else
        evalSequentialStruct_Spacecraft_orbit_hessApprox2 = [];
        solStruct_seq_Spacecraft_orbit_hessApprox2        = [];
    end

    % solve Spacecraft_orbit example using custom coordinate-descent
    solStruct_CD_Spacecraft_orbit = benchmark_fun_cd_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                              commonOpts, ...
                                                              x0);

    cdSolverStructs{end+1} = solStruct_CD_Spacecraft_orbit;

    solStruct_PEN_Spacecraft_orbit = benchmark_fun_pen_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                                commonOpts, ...
                                                                x0);

    penSolverStructs{end+1} = solStruct_PEN_Spacecraft_orbit;
    probNames{end+1}       = sprintf('%s (instance %d of %d with %s)', probStruct_Spacecraft_orbit.Name, kk, numel(degV), commonOpts.solver);

    % just some gap in display output
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')
    fprintf('\n')

    % append the current run to the accumulating results table
    [tableRows, sizeTableRows] = appendResultRow(tableRows, ...
                                sizeTableRows, ...
                                probStruct_Spacecraft_orbit, ...
                                solStruct_CD_Spacecraft_orbit, ...
                                solStruct_seq_Spacecraft_orbit_regularization, ...
                                solStruct_seq_Spacecraft_orbit_hessApprox2, ...
                                solStruct_PEN_Spacecraft_orbit, ...
                                true);

    % plot the scaled first order KKT condition over iterations
    if enable_plot_convergence
            plotConvergence(probNames{end}, ...
                            enable_second_sequential,...
                            evalSequentialStruct_Spacecraft_orbit_regularization,...
                            evalSequentialStruct_Spacecraft_orbit_hessApprox2,...
                            solStruct_CD_Spacecraft_orbit)
    end
end % end of for-loop for Spacecraft_orbit benchmark

% display the results table accumulated over all runs so far
disp(cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames))
disp(cell2table(tableRows,'VariableNames',tableVariableNames))


%% Results table (all benchmarks, all runs)

% final results table accumulated over all runs and all problems
resultsTable = cell2table(tableRows,'VariableNames',tableVariableNames);
disp(resultsTable)

% final size table accumulated over all runs and all problems
sizeTable = cell2table(sizeTableRows,'VariableNames',sizeTableVariableNames);
disp(sizeTable)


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

% remove the added folders from the path again now that the benchmarks
% are done (exactly the folders added at the top of this script)
for ii = 1:numel(addPaths)
    rmpath(addPaths{ii})
end
