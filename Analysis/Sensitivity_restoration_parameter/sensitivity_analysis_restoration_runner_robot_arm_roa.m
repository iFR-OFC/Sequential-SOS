%% ***********************************************************************
%
%  Region-of-attraction Estimation Benchmark Test Runner (N-link robot arm)
%
%  The benchmark solves the ROA problem for the N-link robot arm for
%  N = Nmin:Nmax links (i.e., 2*N states) with polynomial degree deg. In
%  contrast to the other ROA examples, the problem instances vary in the
%  number of states, not in the polynomial degrees.
%
%
%  License: GNU GENERAL PUBLIC LICENSE Version 3
% ***********************************************************************
set(groot, ...
    'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', ...
    'defaultLegendInterpreter', 'latex');

close all
clear
clc

% add the problem specific folders and the shared helper functions
thisDir  = fileparts(mfilename('fullpath'));
addPaths = { ...
    fullfile(fileparts(fileparts(thisDir)),'helperFunctions'), ... % appendResultRow, plotConvergence, perf_profile_cdf, evalSequential
    thisDir, ...                                                 % Nlink problem and solver scripts
    fullfile(thisDir,'robot')};                                  % dynamics and LQR data of the N-link robot arm
for ii = 1:numel(addPaths)
    addpath(addPaths{ii})
end

% enable plotting of convergence for each run
enable_plot_convergence = true;
enable_second_sequential = false;

% run sequential additionally with a clearly infeasible initial guess
enable_seq_badInit = false;


% Hessian estimation methods of the sequential solver to compare
hess_est_method_1 = 'regularization_frobenius';      % our default (see also sequentialCommon.m)
hess_est_method_2 = 'regularization_levenberg';

% common options shared by the methods
commonOpts.maxiter       = 100;
commonOpts.tolerance_opt = 1e-3;
commonOpts.small_prog_count = 10;
commonOpts.maxSolveTime  = 50000; % here very large, because problem are large
commonOpts.almost_opt_count = 10;
commonOpts.solver        = 'mosek';

restoration_para_set_no1 = struct('feasibility_restoration','regularize','sigma_min',0.01,'sigma_max',1);  % default
restoration_para_set_no2 = struct('feasibility_restoration','simple','sigma_min',0.01,'sigma_max',1);      % turn off regularization term
restoration_para_set_no3 = struct('feasibility_restoration','regularize','sigma_min',1,'sigma_max',1);     % always have the regularization
restoration_para_set_no4 = struct('feasibility_restoration','regularize','sigma_min',0.5,'sigma_max',0.5); % always have the regularization (reduced)
restoration_para_set_no5 = struct('feasibility_restoration','regularize','sigma_min',2,'sigma_max',2);     % always have the regularization (increased)
restoration_para_set_no6 = struct('feasibility_restoration','regularize','sigma_min',10,'sigma_max',10);     % always have the regularization (increased)
restoration_para_set_no = {restoration_para_set_no1, restoration_para_set_no2, restoration_para_set_no3,restoration_para_set_no4,restoration_para_set_no5,restoration_para_set_no6};

% MOSEK settings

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

commonOpts.grambasis_reduction= 'none';%'newton-polytope';"zero-diagonal";'none'; 

% only degree 2 to keep computational effort reasonable for larger number
% of states
deg    = 2;

% number of links: the robot arm has 2*N states
Nmin   = 2;
Nmax   = 6;  % n = 2*N


tableVariableNames = {'Prob. No.','Problem Name','no. con. (SDP)','no. dec. (SDP)','Size Gram matrices', ...
    'Build Time (SQ)','Solve Time (SQ)','Iterations (SQ)','time/iter. (SQ)','Final Cost (SQ)', ...
    'Solved (SQ)'};

if enable_second_sequential
    tableVariableNames = [tableVariableNames, ...
        ['Build Time (SQ ' hess_est_method_2 ')'], ...
        ['Solve Time (SQ ' hess_est_method_2 ')'], ...
        ['Iterations (SQ ' hess_est_method_2 ')'], ...
        ['time/iter. (SQ ' hess_est_method_2 ')'], ...
        ['Final Cost (SQ ' hess_est_method_2 ')'], ...
        ['Solved (SQ ' hess_est_method_2 ')']];
end

tableRows = cell(0, numel(tableVariableNames));



% initialize the cell arrays of stored runs (one entry per run)
seqSolverStructs_regularization = {};
seqSolverStructs_hessApprox2 = {};
seqSolverStructs_badInit = {};
cdSolverStructs  = {};
probNames         = {}; % problem name per run (for the evaluation output)
seqSolverStructs_restoration = cell(1, numel(restoration_para_set_no));

% preallocate (only used if the corresponding run is disabled)
evalSequentialStruct_Nlink_hessApprox2 = [];


total_benchmark_time_start = tic;
for rr = 1:numel(restoration_para_set_no)

    commonOpts.feasibility_restoration = restoration_para_set_no{rr}.feasibility_restoration;
    commonOpts.sigma_min               = restoration_para_set_no{rr}.sigma_min;
    commonOpts.sigma_max               = restoration_para_set_no{rr}.sigma_max;

    for kk = 1:(Nmax-Nmin+1)

        % current number of links
        n = Nmin + kk - 1;

        % generate problem structure (dynamics, polynomial dec. variables)
        probStruct_Nlink = generate_prob_struct_nlink_roa(n,deg);

        fprintf('------------------------------------------------------------------------------------------ \n')
        fprintf('Sensitivity Analysis Feasibility Restoration for %s Instance %d of %d. \n', probStruct_Nlink.Name, kk, Nmax-Nmin+1)
        fprintf('------------------------------------------------------------------------------------------\n')


        % generate an initial guess
        x0 = generate_init_guess_nlink_bad_init_roa(probStruct_Nlink);

        % solve Nlink example using sequential SOS
        hess_est_method = hess_est_method_1;
        solStruct_seq_Nlink_regularization = sensitivity_analysis_restoration_fun_sq_robot_arm_roa(probStruct_Nlink, ...
                                                                        commonOpts, ...
                                                                        x0, ...
                                                                        hess_est_method);

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')


        seqSolverStructs_restoration{rr}{end+1} = solStruct_seq_Nlink_regularization;

        % extract size and timing statistic from sequential and add some meta
        % data for plotting
        evalSequentialStruct_Nlink_regularization                 = evalSequential(solStruct_seq_Nlink_regularization);
        evalSequentialStruct_Nlink_regularization.hess_est_method = hess_est_method_1;
        evalSequentialStruct_Nlink_regularization.probNumber      = kk;

        if enable_second_sequential

            hess_est_method = hess_est_method_2;
            solStruct_seq_Nlink_hessApprox2 = sensitivity_analysis_restoration_fun_sq_robot_arm_roa(probStruct_Nlink, ...
                                                                            commonOpts, ...
                                                                            x0, ...
                                                                            hess_est_method);

            fprintf('\n')
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')


            seqSolverStructs_hessApprox2{end+1} = solStruct_seq_Nlink_hessApprox2;

            evalSequentialStruct_Nlink_hessApprox2                 = evalSequential(solStruct_seq_Nlink_hessApprox2);
            evalSequentialStruct_Nlink_hessApprox2.hess_est_method = hess_est_method_2;
            evalSequentialStruct_Nlink_hessApprox2.probNumber      = kk;
        end

        if rr == 1
            probNames{end+1} = sprintf('%s (instance %d of %d)', probStruct_Nlink.Name, kk, Nmax-Nmin+1);
        end

        if enable_second_sequential
            tableRows = appendResultRow(tableRows, probStruct_Nlink, ...
                solStruct_seq_Nlink_regularization, solStruct_seq_Nlink_hessApprox2, true);
        else
            tableRows = appendResultRow(tableRows, probStruct_Nlink, ...
                solStruct_seq_Nlink_regularization, [], true);
        end

    end
end


total_benchmark_time = toc(total_benchmark_time_start);
total_benchmark_time_h = total_benchmark_time/3600;

fprintf('Total benchmark time: %f second\n', total_benchmark_time);
fprintf('Total benchmark time: %f minutes\n', total_benchmark_time/60);
fprintf('Total benchmark time: %f hours\n', total_benchmark_time_h);



%% Performance Profile (Dolan & More, Math. Program. 91, 2002)

restoration_1 = seqSolverStructs_restoration{1};
restoration_2 = seqSolverStructs_restoration{2};
restoration_3 = seqSolverStructs_restoration{3};
restoration_4 = seqSolverStructs_restoration{4};
restoration_5 = seqSolverStructs_restoration{5};
restoration_6 = seqSolverStructs_restoration{6};

seqMethodStructs = {restoration_1, restoration_2, restoration_3, restoration_4, restoration_5, restoration_6};
seqMethodNames   = {'restoration_1', 'restoration_2', 'restoration_3', 'restoration_4', 'restoration_5', 'restoration_6'};

solverNames = cell(1, numel(seqMethodNames));
for s = 1:numel(seqMethodNames)
    solverNames{s} = ['Sequential (' seqMethodNames{s} ')'];
end

plotPerformanceProfiles_restoration(seqMethodStructs, solverNames, commonOpts.maxSolveTime, probNames)


% % display the results table accumulated over all runs
resultsTable = cell2table(tableRows,'VariableNames',tableVariableNames);
disp(resultsTable)

