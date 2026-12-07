%% ***********************************************************************
% 
%  Region-of-attraction Estimation sensitivity analysis (initial guess) Test Runner
% 
% 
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


date_of_sensitivity_analysis_intial_guess = string(datetime("today","Format","dd-MMM-yyyy"));
name_of_sensitivity_analysis_intial_guess = 'sensitivity_initial_guess';

% get versions
matlabVersion = version;
casadiVersion = casadi.CasadiMeta.version;


% add the problem specific folders and the shared helper functions
runnerDir = pwd;
addPaths  = { ...
    fullfile(runnerDir,'aircraft_roa'), ...
    fullfile(runnerDir,'jet_engine_ctrl_design'), ...
    fullfile(runnerDir,'spacecraft_orbit_cbf_clf'), ...
    fullfile(runnerDir,'../../','helperFunctions')};

for ii = 1:numel(addPaths)
    addpath(addPaths{ii})
end

% enable plotting of convergence for each run
enable_plot_convergence  = false;
enable_second_sequential = true;

% Hessian estimation methods of the sequential solver to compare
hess_est_method_1 = 'regularization_frobenius'; % our default (see also sequentialCommon.m)
hess_est_method_2 = 'damped_bfgs';              % 'damped_bfgs', 'regularization_levenberg', 'regularization_mirror', 'regularization_frobenius'

% common options shared by the methods
commonOpts.maxiter       = 500;
commonOpts.tolerance_opt = 1e-4;
commonOpts.eps_cost      = 1e-6;
commonOpts.small_prog_count = 10;
commonOpts.maxSolveTime     = 3600;
commonOpts.almost_opt_count = 10;
commonOpts.solver           =  'mosek';
commonOpts.miniter          = 5; % minimum iterations before an aborted CD run still counts as successful

% MOSEK settings
commonOpts.sdp_solver_opts.mosek_param = struct('MSK_IPAR_NUM_THREADS',1);
commonOpts.sdp_solver_opts.mosek_echo = 0;

commonOpts.grambasis_reduction= 'none';%'newton-polytope';"zero-diagonal";'none'; 

% variable names of the results table (one row per run)
tableVariableNames = {'Prob. No.','Problem Name','no. con. (SDP)','no. dec. (SDP)','Size Gram matrices', ...
    'Build Time (CD)','Build Time (SQ)','Solve Time (CD)','Solve Time (SQ)', ...
    'Iterations (CD)','Iterations (SQ)','time/iter. (CD)','time/iter. (SQ)','Final Cost (CD)','Final Cost (SQ)', ...
    'Solved (CD)','Solved (SQ)'};

% extend the results table by the sequential run with the second Hessian
% estimation method (cf. enable_second_sequential)
if enable_second_sequential
    tableVariableNames = [tableVariableNames, ...
        ['Build Time (SQ ' hess_est_method_2 ')'], ...
        ['Solve Time (SQ ' hess_est_method_2 ')'], ...
        ['Iterations (SQ ' hess_est_method_2 ')'], ...
        ['time/iter. (SQ ' hess_est_method_2 ')'], ...
        ['Final Cost (SQ ' hess_est_method_2 ')'], ...
        ['Solved (SQ ' hess_est_method_2 ')']];
end

% initialize the cell array that accumulates one row per run of the
% results table (one column per table variable)
tableRows = cell(0, numel(tableVariableNames));


% initialize the cell arrays of stored runs (one entry per run)
seqSolverStructs_regularization = {};
seqSolverStructs_hessApprox2    = {};
cdSolverStructs                 = {};
probNames                       = {}; % problem name per run (for the evaluation output)


total_sensitivity_analysis_intial_guess_time_start = tic;


%% Aircraft (Region-of-attraction)

% For sensitivity we fix the polynomials degree
degV = {2};
degS = {2:4};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_Aircraft = generateAircraft_probStruct(degV{kk},degS{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('Region-of-Attraction Estimation Initial Guess Sensitivity for %s Instance %d of %d. \n', probStruct_Aircraft.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % Vary initial guess
    x0 = generate_init_guess_sensitivity_analysis_aircraft_roa(probStruct_Aircraft);

    for kkk = 1:numel(x0)

        % solve Aircraft example with two states using sequential SOS
        hess_est_method = hess_est_method_1;
        solStruct_seq_Aircraft_regularization = sensitivity_analysis_initial_guess_fun_sq_roa(probStruct_Aircraft, ...
                                                                                            commonOpts, ...
                                                                                            x0{kkk}, ...
                                                                                            hess_est_method);

        seqSolverStructs_regularization{end+1} = solStruct_seq_Aircraft_regularization;

        % extract size and timing statistic from sequential
        evalSequentialStruct_Aircraft_regularization                 = evalSequential(solStruct_seq_Aircraft_regularization);
        evalSequentialStruct_Aircraft_regularization.hess_est_method = hess_est_method_1;
        evalSequentialStruct_Aircraft_regularization.probNumber      = kk*kkk;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        if enable_second_sequential

            hess_est_method = hess_est_method_2;
            solStruct_seq_Aircraft_hessApprox2 = sensitivity_analysis_initial_guess_fun_sq_roa(probStruct_Aircraft, ...
                                                                                            commonOpts, ...
                                                                                            x0{kkk}, ...
                                                                                            hess_est_method);

            seqSolverStructs_hessApprox2{end+1} = solStruct_seq_Aircraft_hessApprox2;

            % just some gap in display output
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')

            % extract size and timing statistic from sequential
            evalSequentialStruct_Aircraft_hessApprox2                 = evalSequential(solStruct_seq_Aircraft_hessApprox2);
            evalSequentialStruct_Aircraft_hessApprox2.hess_est_method = hess_est_method_2;
            evalSequentialStruct_Aircraft_hessApprox2.probNumber      = kk*kkk;
        end

        % solve Aircraft example with two states using custom coordinate-descent
        solStruct_CD_Aircraft = sensitivity_analysis_initial_guess_fun_cd_roa(probStruct_Aircraft, ...
                                                                               commonOpts, ...
                                                                               x0{kkk});

        cdSolverStructs{end+1} = solStruct_CD_Aircraft;
        probNames{end+1}       = sprintf('%s (instance %d of %d)', probStruct_Aircraft.Name, kk, numel(degV));

        % append the current run to the accumulating results table
        tableRows = appendResultRow(tableRows, ...
                                    probStruct_Aircraft, ...
                                    solStruct_CD_Aircraft, ...
                                    solStruct_seq_Aircraft_regularization, ...
                                    solStruct_seq_Aircraft_hessApprox2, ...
                                    true);
        
        
  


    end

end % end of for-loop for Aircraft

% display the results table accumulated over all runs so far
disp(cell2table(tableRows,'VariableNames',tableVariableNames))


%% Jet-Engine (Control Design)

% For sensitivity we fix the polynomials degree
degV = {2};
degK = {1:2};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_JetEngine = generate_prob_struct_jet_engine_ctrl_design(degV{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('Control Design Initial Guess Sensitivity for %s Instance %d of %d. \n', probStruct_JetEngine.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % Vary initial guess
    x0 = generate_init_guess_sensitivity_analysis_jet_engine_ctrl_design(probStruct_JetEngine);

    for kkk = 1:numel(x0)

        % solve Jet-Engine example using sequential SOS
        hess_est_method = hess_est_method_1;
        solStruct_seq_JetEngine_regularization = sensitivity_analysis_initial_guess_fun_sq_ctrl_design(probStruct_JetEngine, ...
                                                                                                       commonOpts, ...
                                                                                                       x0{kkk}, ...
                                                                                                       hess_est_method);

        seqSolverStructs_regularization{end+1} = solStruct_seq_JetEngine_regularization;

        % extract size and timing statistic from sequential
        evalSequentialStruct_JetEngine_regularization                 = evalSequential(solStruct_seq_JetEngine_regularization);
        evalSequentialStruct_JetEngine_regularization.hess_est_method = hess_est_method_1;
        evalSequentialStruct_JetEngine_regularization.probNumber      = kk*kkk;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        if enable_second_sequential

            hess_est_method = hess_est_method_2;
            solStruct_seq_JetEngine_hessApprox2 = sensitivity_analysis_initial_guess_fun_sq_ctrl_design(probStruct_JetEngine, ...
                                                                                                       commonOpts, ...
                                                                                                       x0{kkk}, ...
                                                                                                       hess_est_method);

            seqSolverStructs_hessApprox2{end+1} = solStruct_seq_JetEngine_hessApprox2;

            % just some gap in display output
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')

            % extract size and timing statistic from sequential
            evalSequentialStruct_JetEngine_hessApprox2                 = evalSequential(solStruct_seq_JetEngine_hessApprox2);
            evalSequentialStruct_JetEngine_hessApprox2.hess_est_method = hess_est_method_2;
            evalSequentialStruct_JetEngine_hessApprox2.probNumber      = kk*kkk;
        end

        % solve Jet-Engine example using custom coordinate-descent
        solStruct_CD_JetEngine = sensitivity_analysis_initial_guess_fun_cd_ctrl_design(probStruct_JetEngine, ...
                                                                                       commonOpts, ...
                                                                                       x0{kkk});

        cdSolverStructs{end+1} = solStruct_CD_JetEngine;
        probNames{end+1}       = sprintf('%s (instance %d of %d)', probStruct_JetEngine.Name, kk, numel(degV));

        % append the current run to the accumulating results table
        tableRows = appendResultRow(tableRows, ...
                                    probStruct_JetEngine, ...
                                    solStruct_CD_JetEngine, ...
                                    solStruct_seq_JetEngine_regularization, ...
                                    solStruct_seq_JetEngine_hessApprox2, ...
                                    true);

    end

end % end of for-loop for Jet-Engine

% display the results table accumulated over all runs so far
disp(cell2table(tableRows,'VariableNames',tableVariableNames))


%% Spacecraft (orbit) (CBF-CLF)

% For sensitivity we fix the polynomials degree
degV = {2};
degH = {2};
degK = {1};


for kk = 1:numel(degV)

    % generate problem structure (dynamics, polynomial dec. variables)
    probStruct_Spacecraft_orbit = generate_prob_struct_spacecraft_orbit_cbf_clf(degV{kk},degH{kk},degK{kk});

    fprintf('------------------------------------------------------------------------------------------ \n')
    fprintf('CBF-CLF Initial Guess Sensitivity for %s Instance %d of %d. \n', probStruct_Spacecraft_orbit.Name, kk, numel(degV))
    fprintf('------------------------------------------------------------------------------------------\n')

    % Vary initial guess
    x0 = generate_init_guess_sensitivity_analysis_spacecraft_orbit_cbf_clf(probStruct_Spacecraft_orbit);

    for kkk = 1:numel(x0)

        % solve Spacecraft (orbit) example using sequential SOS
        hess_est_method = hess_est_method_1;
        solStruct_seq_Spacecraft_orbit_regularization = sensitivity_analysis_initial_guess_fun_sq_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                                                                         commonOpts, ...
                                                                                                         x0{kkk}, ...
                                                                                                         hess_est_method);

        seqSolverStructs_regularization{end+1} = solStruct_seq_Spacecraft_orbit_regularization;

        % extract size and timing statistic from sequential
        evalSequentialStruct_Spacecraft_orbit_regularization                 = evalSequential(solStruct_seq_Spacecraft_orbit_regularization);
        evalSequentialStruct_Spacecraft_orbit_regularization.hess_est_method = hess_est_method_1;
        evalSequentialStruct_Spacecraft_orbit_regularization.probNumber      = kk*kkk;

        % just some gap in display output
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')
        fprintf('\n')

        if enable_second_sequential

            hess_est_method = hess_est_method_2;
            solStruct_seq_Spacecraft_orbit_hessApprox2 = sensitivity_analysis_initial_guess_fun_sq_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                                                                         commonOpts, ...
                                                                                                         x0{kkk}, ...
                                                                                                         hess_est_method);

            seqSolverStructs_hessApprox2{end+1} = solStruct_seq_Spacecraft_orbit_hessApprox2;

            % just some gap in display output
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')
            fprintf('\n')

            % extract size and timing statistic from sequential
            evalSequentialStruct_Spacecraft_orbit_hessApprox2                 = evalSequential(solStruct_seq_Spacecraft_orbit_hessApprox2);
            evalSequentialStruct_Spacecraft_orbit_hessApprox2.hess_est_method = hess_est_method_2;
            evalSequentialStruct_Spacecraft_orbit_hessApprox2.probNumber      = kk*kkk;
        end

        % solve Spacecraft (orbit) example using custom coordinate-descent
        solStruct_CD_Spacecraft_orbit = sensitivity_analysis_initial_guess_fun_cd_cbf_clf(probStruct_Spacecraft_orbit, ...
                                                                                        commonOpts, ...
                                                                                        x0{kkk});

        cdSolverStructs{end+1} = solStruct_CD_Spacecraft_orbit;
        probNames{end+1}       = sprintf('%s (instance %d of %d)', probStruct_Spacecraft_orbit.Name, kk, numel(degV));

        % append the current run to the accumulating results table
        tableRows = appendResultRow(tableRows, ...
                                    probStruct_Spacecraft_orbit, ...
                                    solStruct_CD_Spacecraft_orbit, ...
                                    solStruct_seq_Spacecraft_orbit_regularization, ...
                                    solStruct_seq_Spacecraft_orbit_hessApprox2, ...
                                    true);

    end

end % end of for-loop for Spacecraft (orbit)

% display the results table accumulated over all runs so far
disp(cell2table(tableRows,'VariableNames',tableVariableNames))



total_sensitivity_analysis_intial_guess_time = toc(total_sensitivity_analysis_intial_guess_time_start);
total_sensitivity_analysis_intial_guess_time_h = total_sensitivity_analysis_intial_guess_time/3600;

fprintf('Total sensitivity analysis (initial guess) time: %f second\n', total_sensitivity_analysis_intial_guess_time);
fprintf('Total sensitivity analysis (initial guess) time: %f minutes\n', total_sensitivity_analysis_intial_guess_time/60);
fprintf('Total sensitivity analysis (initial guess) time: %f hours\n', total_sensitivity_analysis_intial_guess_time_h);


% %% Store sensitivity analysis (initial guess) data

fprintf('\n')
fprintf('Store sensitivity analysis (initial guess) data in .mat file\n')
fprintf('\n')

save([name_of_sensitivity_analysis_intial_guess '_' commonOpts.solver '.mat'],...         % name of .mat files
     "name_of_sensitivity_analysis_intial_guess",... 
         "total_sensitivity_analysis_intial_guess_time_h",...
     'casadiVersion',...                    % store the used casadi version
     'date_of_sensitivity_analysis_intial_guess',...                % date when the sensitivity analysis (initial guess) was generated
     'matlabVersion',...                    % store the matlab version
     'probNames',...                        % names for each run
     'cdSolverStructs',...                  % struct containing stats and solution for CD
     'seqSolverStructs_hessApprox2',...     % struct containing stats and solution for the sequential with alternative hessian estimation
     'seqSolverStructs_regularization',...  % struct containing stats and solution for the sequential with default hessian estimation
     'commonOpts',...                       % shared options
     'enable_second_sequential', ...        % flag to enable second sequential run with alternative hessian approx
     'enable_plot_convergence', ...         % flag to enable plot of convergence
     'hess_est_method_1', ...               % default hessian estimation method (needed as string for plotting)
     'hess_est_method_2', ...               % second hessian estimation method
     'tableRows', ...                       % table with result
     'tableVariableNames')                  % column names for table

fprintf('\n')

 %% Performance Profile (Dolan & More, Math. Program. 91, 2002)


fprintf('Evaluate sensitivity analysis (initial guess) ... \n')
fprintf('\n')
% sequential runs stored per Hessian estimation method (cf. hess_est_method)
seqMethodStructs = {seqSolverStructs_regularization};
seqMethodNames   = {hess_est_method_1};
if enable_second_sequential
    seqMethodStructs{end+1} = seqSolverStructs_hessApprox2;
    seqMethodNames{end+1}   = hess_est_method_2;
end

% solver names: one sequential solver per Hessian estimation method plus coordinate descent
solverNames = cell(1, numel(seqMethodNames) + 1);
for s = 1:numel(seqMethodNames)
    solverNames{s} = ['SQ (' seqMethodNames{s} ', ' commonOpts.solver ')'];
end
solverNames{end} = ['CD',' (' commonOpts.solver ')'];

% evaluate the stored test data: shifted geometric means and the
% performance profile plots (legend labels passed as inputs)
plotPerformanceProfiles_sensitivity_inital_guess(seqMethodStructs, ...
                                                cdSolverStructs, ...
                                                solverNames, ...
                                                commonOpts.maxSolveTime, ...
                                                probNames)



% final results table accumulated over all runs and all problems
resultsTable = cell2table(tableRows,'VariableNames',tableVariableNames);
disp(resultsTable)



% remove the added folders from the path again now that the sensitivity analysis (initial guess)s
% are done (exactly the folders added at the top of this script)
for ii = 1:numel(addPaths)
    rmpath(addPaths{ii})
end
