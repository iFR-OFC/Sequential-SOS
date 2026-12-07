function solStruct = benchmark_fun_cd_barrier_cert(probStruct,commonOpts,x0)

% de-pack for better readability
x       = probStruct.x;
u       = probStruct.u;
f       = probStruct.f;
g       = probStruct.g;
s1      = probStruct.s1;
s2      = probStruct.s2;
s3      = probStruct.s3;
s4      = probStruct.s4;
B       = probStruct.B;
kappa   = probStruct.kappa;
b       = probStruct.b;

l = 1e-6*(x'*x);

umin = probStruct.umin;
umax = probStruct.umax;


%% setup solver
startBuildTime = tic;

% setup first solver
sos = struct('x',[s1;s2;s3;s4;kappa],... % decision variables
             'p',[B;b]);    % parameter

% SOS constraints
sos.('g') = [
             s2;
             s3;
             s4;
             s1*(B-b) - nabla(B,x)*subs(f,u,kappa);
             s2*(B-b) + kappa - umin;
             s3*(B-b) + umax - kappa;
             s4*(B-b) - g
            ];

% states + constraint cones
opts.Kx           = struct('lin', length(sos.x));
opts.Kc           = struct('sos', length(sos.g));
opts.error_on_fail = 0; % we do our own check in the main loop

if  strcmpi(commonOpts.solver,'mosek')

    opts.sdpsol_options.mosek_param = commonOpts.sdp_solver_opts.mosek_param;
    opts.sdpsol_options.mosek_echo  = commonOpts.sdp_solver_opts.mosek_echo;

elseif strcmpi(commonOpts.solver,'clarabel')

    opts.sdpsol_options.clarabel = commonOpts.sdp_solver_opts;

elseif strcmpi(commonOpts.solver,'scs')

    opts.sdpsol_options.scs = commonOpts.sdp_solver_opts;

end
opts.grambasis_reduction = commonOpts.grambasis_reduction;

% solver for multiplier
S1 = casos.sossol('S1',commonOpts.solver,sos,opts);

% setup second solver
cost = dot(g-(B-b),g-(B-b));

sos = struct('x',[B;b],...            % decision variables
    'f',cost,...                     % cost
    'p',[s1;s2;s3;s4;kappa]);  % parameter

% SOS constraints
sos.('g') = [
             b - 1e-6;
             s1*(B-b) - nabla(B,x)*subs(f,u,kappa);
             s2*(B-b) + kappa - umin;
             s3*(B-b) + umax - kappa;
             s4*(B-b) - g
            ];

% states + constraint cones
opts      = struct;
opts.Kx   = struct('lin', length(sos.x));
opts.Kc   = struct('sos', length(sos.g));
opts.error_on_fail = 0; % we do our own check in the main loop

if  strcmpi(commonOpts.solver,'mosek')

    opts.sdpsol_options.mosek_param = commonOpts.sdp_solver_opts.mosek_param;
    opts.sdpsol_options.mosek_echo  = commonOpts.sdp_solver_opts.mosek_echo;

elseif strcmpi(commonOpts.solver,'clarabel')

    opts.sdpsol_options.clarabel = commonOpts.sdp_solver_opts;

elseif strcmpi(commonOpts.solver,'scs')

    opts.sdpsol_options.scs = commonOpts.sdp_solver_opts;

end
opts.grambasis_reduction = commonOpts.grambasis_reduction;

% setup solver: solve for Lyapunov function
S2 = casos.sossol('S2',commonOpts.solver,sos,opts);

% functions for KKT condition

% common constraints for Lagrangian (same order as sequential solver)
g_common  = [
             s2;
             s3;
             s4;
             b - 1e-4;
             s1*(B-b) - nabla(B,x)*subs(f,u,kappa);
             s2*(B-b) + kappa - umin;
             s3*(B-b) + umax - kappa;
             s4*(B-b) - g
            ];

% same order as initial guess for decision variables
sos_x     = [B;s1;s2;s3;s4;kappa;b];

% get lagrange multiplier
lam_gs    = casos.PS.sym('lam_gs', sparsity(g_common));

% lagrangian
lagrangian = casos.PS(cost + dot(lam_gs,g_common));

% derivative lagrangian
eval_gradLag  =  casos.Function('f',{sos_x,lam_gs}, { norm(jacobian( poly2basis(lagrangian), poly2basis(sos_x) ),inf) });

% inf. norm of constraints (for scaled termination criterion)
eval_gradLag_inf_norm  =  casos.Function('f',{sos_x,lam_gs}, { norm(poly2basis(casos.PS(dot(lam_gs,g_common))),inf) });

% cost function of the V-step (needed to evaluate the cost at the zeroth
% iterate/initial guess, cf. SequentialCommon: eval_cost of full(nlsos.f))
eval_cost = casos.Function('f',{sos_x}, { cost });

totalBuildTime = toc(startBuildTime);

%% Preparation

startSolve_mainLoop = tic;


start_init_time = tic;
% initial guess [B;kappa;b] (same ordering as in x0)
sol2_x = [x0(1);
         x0(end)];

fprintf('------------------------------------------------------------------------------------------\n')
fprintf('Custom Coordinate Descent for Barrier Certificate\n')
fprintf('------------------------------------------------------------------------------------------\n')
fprintf('-------------------------------------------------------\n')
fprintf('Settings \n ')
fprintf('Solver\t\t\t\t- %s\n ', commonOpts.solver);
fprintf('Maximum iterations\t\t- %d\n ', commonOpts.maxiter);
fprintf(['' char(949) '_opt\t\t\t\t- %d\n'],commonOpts.tolerance_opt);
fprintf('-------------------------------------------------------\n');
fprintf('\n');
fprintf('Solver build time \t\t:  %0.2d s\n', totalBuildTime);
fprintf('Start solving ... \n');
fprintf('\n');

% x_prev for termination criterion; take initial guess as first "previous"
% iteration
x_prev = x0;

% fallback final solution (same order as the sequential solver) in case the
% loop breaks before the first full iterate
sol_x_it = x0;

UNIFIED_RETURN_STATUS = 'SOLVER_RET_SUCCESS';

useBisection = false;

% number of initial-guess restarts needed until the problem became feasible
initial_guess_trials = 1;

% first-order KKT residual per iteration; entries beyond the last completed
% iteration stay inf (e.g. if a subsolver was infeasible)
nabla_L        = inf;
nabla_L_scaled = inf;

% no subsolver time at the zeroth iterate
solvetime_all1(1) = 0;
solvetime_all2(1) = 0;

% zeroth iterate (initial guess)
cost_CD(1) = full(eval_cost(x0));

% no multipliers available at the initial guess -> use zeros (cf. sequential)
lam_gs_0 = casos.PD(sparsity(lam_gs),zeros(lam_gs.nnz,1));

% no previous iterate at the zeroth iterate (x_prev = x0)
inf_delta_x_0 = norm(full(poly2basis(x_prev)),inf);

lam_prev        = lam_gs_0;
inf_delta_lam_0 = norm(full(poly2basis(lam_gs_0)),inf);

nabla_L(1)        = full(eval_gradLag(x0,lam_gs_0));
inf_g_0           = full(eval_gradLag_inf_norm(x0,lam_gs_0));
nabla_L_scaled(1) = (nabla_L(1)*inf_delta_x_0 - inf_g_0)/max(1,abs(cost_CD(1)));

% display output header
fprintf('------------------------------------------------------------------------------------------\n');
fprintf('%-8s%-15s%-15s%-15s%-15s\n','iter','obj',['||' char(916) 'x' '||_inf'],['||' char(916) char(955) '||_inf'],'||dLdx||');
fprintf('------------------------------------------------------------------------------------------\n');

% display output current iterate (zeroth iteration = initial guess)
fprintf('%-8d%-15g%-15g%-15g%-15g\n',0,cost_CD(1),inf_delta_x_0,inf_delta_lam_0,nabla_L(1));

buildBisecTime = 0;
solveBisecTime  = 0;
meas_time_kkt = 0;
solved = 1;

% counter until solution is marked almost optimal
counter_almost_opt_iter    = 0;
counter_small_progress     = 0;

% flag to indicate that the maximum solve time was reached
time_limit_reached = false;

init_time = toc(start_init_time);

%% Main-loop (B-s-iteration)
% real k-th iteration runs at iter = k+1 (cf. sequential)

maxIter = commonOpts.maxiter;
maxTime = commonOpts.maxSolveTime;

if ~isfield(commonOpts,'almost_opt_count'), commonOpts.almost_opt_count = 10; end


for iter = 2:maxIter+1


    %% s-step
    s1start = tic;
    % second fall-back
    if useBisection
        startBuildBisec = tic;
        useBisection = false;
        s1_ok = false;

        % solver 1: s1-step
        sos0 = struct('x',[s1;s2;s3;s4;kappa],... % decision variables
                      'f',-b,...
                      'p',B);    % parameter

        % SOS constraints
        sos0.('g') = [
                        s2;
                        s3;
                        s4;
                        s1*(B-b) - nabla(B,x)*subs(f,u,kappa);
                        s2*(B-b) + kappa - umin;
                        s3*(B-b) + umax - kappa;
                        s4*(B-b) - g
                     ];


        % states + constraint are SOS cones
        opts = [];
        opts.Kx = struct('lin', length(sos0.x));
        opts.Kc = struct('sos', length(sos0.g));
        opts.sossol = commonOpts.solver;
        opts.error_on_fail = 0;
        opts.sossol_options.grambasis_reduction = commonOpts.grambasis_reduction;

        % bisection fallback uses mosek: pass its params only if configured
        if  strcmpi(commonOpts.solver,'mosek')

            opts.sossol_options.sdpsol_options.mosek_param = commonOpts.sdp_solver_opts.mosek_param;
            opts.sossol_options.sdpsol_options.mosek_echo  = commonOpts.sdp_solver_opts.mosek_echo;

        elseif strcmpi(commonOpts.solver,'clarabel')

            opts.sossol_options.sdpsol_options.clarabel = commonOpts.sdp_solver_opts;

        elseif strcmpi(commonOpts.solver,'scs')

            opts.sossol_options.sdpsol_options.scs = commonOpts.sdp_solver_opts;

        end

        % build bisection solver
        S0 = casos.qcsossol('S','bisection',sos0,opts);
        buildBisecTime = toc( startBuildBisec );

        % evaluate
        solveBisecTime = tic;
            sol0 = S0('p',casos.PD(sol2_x(1)));
        solveBisecTime = toc(solveBisecTime);

        switch(S0.stats.UNIFIED_RETURN_STATUS)
            case {'SOLVER_RET_SUCCESS'}

                sol1_x = sol0.x;
                % break; % take the first feasible level set

            otherwise
                UNIFIED_RETURN_STATUS = S0.stats.UNIFIED_RETURN_STATUS;
                break
        end

    else
        sol1 = S1('p',sol2_x);

        s1_ok = strcmp(S1.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS');
        if s1_ok
            sol1_x = sol1.x;
            UNIFIED_RETURN_STATUS = S1.stats.UNIFIED_RETURN_STATUS;
        else
            % if we just made a few iterations and become infeasible we
            % assume the initial guess is bad
            if iter <= 2

                sol1_x = x0(2:end-1);

                initial_guess_trials = 2;

                fprintf('Infeasible in solver 1 in iteration %d. We provide another initial guess. \n',iter-1)

            else
                fprintf('Infeasible in solver 1 in iteration %d; retaining previous iterate\n', iter-1);
                UNIFIED_RETURN_STATUS = S1.stats.UNIFIED_RETURN_STATUS;
                break
            end
        end
    end

    solvetime_all1(iter) =  toc(s1start);

    % B-step
    S2start = tic;

    sol2 = S2('p',sol1_x);

    cost_CD(iter) = full(sol2.f);

    solvetime_all2(iter) = toc(S2start);

    if strcmp(S2.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS')
        % extract solution
        sol2_x = sol2.x;
    else
        if iter <= 2
            fprintf('Infeasible in solver 2 in iteration %d. We try a third initial guess! \n',iter-1)
            UNIFIED_RETURN_STATUS = S2.stats.UNIFIED_RETURN_STATUS;
            useBisection = true;
            initial_guess_trials = 3;
        else
            fprintf('Infeasible in solver 2 in iteration %d; retaining previous iterate\n', iter-1);
            UNIFIED_RETURN_STATUS = S2.stats.UNIFIED_RETURN_STATUS;
        end

        % only break, in case we do not run the third initial guess
        if ~useBisection
            break
        end

    end

    % only check if we did not run the bisection to get a feasible initial
    % guess
    if ~useBisection

        eval_kkt_con_start = tic;

        % lam of s2,s3,s4 (s2,s3 are nu-vectors) from S1, rest from S2
        if s1_ok
            % in same order as g_common (pairs correctly in dot(lam_gs_it,g_common))
            lam_gs_it = [sol1.lam_g(1:length([s2;s3;s4]));  % s2,s3,s4 = g_common(1:k) from S1
                         sol2.lam_g];                       % b-1e-4 + product terms = g_common(k+1:end) from S2
        else
            % in case S1 was infeasible, set multiplier to zero
            lam_gs_it = [zeros(length([s2;s3;s4]),1);        % s2,s3,s4 from S1 (infeasible -> zero)
                         sol2.lam_g];                       % b-1e-4 + product terms from S2
        end

        % dec vars: B,b from S2; s1..s4,kappa from S1
        sol_x_it  = [sol2.x(1);     % B from S2
                     sol1_x;        % s1,s2,s3,s4,kappa from S1
                     sol2.x(end)];  % b from S2

        % for scaled termination
        delta_x     = sol_x_it - x_prev;
        inf_delta_x = norm(full(poly2basis(delta_x)),inf);

        inf_delta_lam = norm(full(poly2basis(lam_gs_it- lam_prev) ),inf);

        % evaluate first order KKT at current iterate
        nabla_L(iter) = full(eval_gradLag( sol_x_it,lam_gs_it));

        % inf. norm of lambda*constraint(s)
        inf_g   = full(eval_gradLag_inf_norm(sol_x_it,lam_gs_it));

        % just for plotting
        nabla_L_scaled(iter) = (nabla_L(iter)*inf_delta_x - inf_g )/max(1,abs(full(sol2.f)));

        meas_time_kkt(iter) = toc(eval_kkt_con_start);

        % display output header every 10th iteration
        if ~mod(iter-1,10) && iter-1 > 0
            fprintf('%-8s%-15s%-15s%-15s%-15s\n','iter','obj',['||' char(916) 'x' '||_inf'],['||' char(916) char(955) '||_inf'],'||dLdx||');
            fprintf('------------------------------------------------------------------------------------------\n');
        end

        % display output current iterate
        fprintf('%-8d%-15g%-15g%-15g%-15g\n',iter-1,cost_CD(iter),inf_delta_x,inf_delta_lam,nabla_L(iter));

        % scaled termination criterion
        if nabla_L(iter) <= (commonOpts.tolerance_opt*max(1,abs(full(sol2.f))) + inf_g )/inf_delta_x
            break
        else
            % set current iterate to previous iterate
            x_prev   = sol_x_it;
            lam_prev = lam_gs_it;
        end

        % check if current iterate is solved to an acceptable level
        if nabla_L(iter) <= (10*commonOpts.tolerance_opt*max(1,abs(full(sol2.f))) + inf_g )/inf_delta_x

            % increase counter
            counter_almost_opt_iter = counter_almost_opt_iter +1;

            % we have 5-10 in a row, seems we solved it to an acceptable level/almost optimal
            if counter_almost_opt_iter >= commonOpts.almost_opt_count
                solved = 4;
                break
            end
        else
            % if current iterate is not solved to an acceptable level, reset counter
            counter_almost_opt_iter = 0;
        end

        if abs(cost_CD(iter) - cost_CD(iter-1)) <= commonOpts.eps_cost
            counter_small_progress =  counter_small_progress +1;

            if counter_small_progress >= commonOpts.small_prog_count
                    solved = 5;
                    break
            end

        else
            % reset
            counter_small_progress = 0;
        end

    end % check if we need bisection

    % at the end of the loop, check solve time
    if toc(startSolve_mainLoop) >= maxTime && iter <= maxIter
        % abort: maximum solve time reached
        time_limit_reached = true;
        break
    end

end % end for-loop (inner)

totalSolveTime = toc(startSolve_mainLoop) - buildBisecTime;

% number of real CD iterations; the zeroth iterate (initial guess) is stored
% at index 1 and is not counted (cf. sequential solver: stats.iterations = iter-1)
numIter = iter - 1;

%% Check and prepare output

% ************************************************************************
% check if coordinate-descent was infeasible after a few iterations
% Note: in this case we did not reach the termination criterion, but have a
% feasible solution

% Meaning: the run only counts as successful if a subsolver became
% infeasible after a minimum number of iterations (commonOpts.miniter)
% and the cost function made some progress over these iterations;
% otherwise the run is marked as RET_LIMITED
if ~strcmp(UNIFIED_RETURN_STATUS,'SOLVER_RET_SUCCESS') && iter <= maxIter

    if numIter >= commonOpts.miniter && abs(cost_CD(1) - cost_CD(end)) > commonOpts.tolerance_opt

        UNIFIED_RETURN_STATUS = 'SOLVER_RET_SUCCESS';
        solved = 2;
    else
        UNIFIED_RETURN_STATUS = 'RET_LIMITED';
    end
end


% check the case with max. iter i.e. it might be CD just needs many
% iterations to converge according to KKT conditions, yet, the solution
% might be already close

% we are feasible, but are not converged until max. iter or max. time
if (strcmp(UNIFIED_RETURN_STATUS,'SOLVER_RET_SUCCESS') && iter >= maxIter) || time_limit_reached
    UNIFIED_RETURN_STATUS = 'RET_LIMITED';
end
% ************************************************************************

% summary output
fprintf('------------------------------------------------------------------------------------------ \n')
if strcmp(UNIFIED_RETURN_STATUS,'SOLVER_RET_SUCCESS') && solved == 1
    fprintf('Solution status: Optimal solution found\n')
elseif solved == 2
    fprintf('Solution status: Abort midway. Solved to feasible point, but did not reach KKT point\n')
elseif solved == 4
    fprintf('Solution status: Almost optimal.\n')
elseif solved == 5
    fprintf('Solution status: Small objective progress.\n')
elseif time_limit_reached
    fprintf('Solution status: Maximum solve time reached\n')
elseif strcmp(UNIFIED_RETURN_STATUS,'RET_LIMITED') && iter > maxIter
    fprintf('Solution status: Maximum number of iterations reached\n')
else
    fprintf('Solution status: Problem infeasible.\n')
end

fprintf('Solution time: %.4f s\n',totalSolveTime)
fprintf('Build time: %.4f s\n',totalBuildTime + buildBisecTime)
fprintf('Total time: %.4f s\n',totalBuildTime + buildBisecTime + totalSolveTime)
fprintf('------------------------------------------------------------------------------------------ \n')

% pad diagnostic arrays to numIter+1 entries (index 1 = zeroth iterate) so
% that they line up with 0:stats.iterations in the convergence plots
cost_CD(end+1:numIter+1)        = cost_CD(end);
nabla_L(end+1:numIter+1)        = inf;
nabla_L_scaled(end+1:numIter+1) = inf;

stats.iterations            = numIter;
stats.UNIFIED_RETURN_STATUS = UNIFIED_RETURN_STATUS;
stats.cost                  = cost_CD;
stats.nabla_L               = nabla_L;
stats.nabla_L_scaled        = nabla_L_scaled;

stats.initial_guess_trials  = initial_guess_trials;

stats.totalSolveTime     = totalSolveTime;
stats.totalBuildTime     = totalBuildTime + buildBisecTime;
stats.init_time          = init_time;
stats.eval_kkt_time      = sum(meas_time_kkt);
stats.time_per_iteration = stats.totalSolveTime / stats.iterations;

% write to struct
stats.solver1_stats      = S1.stats;
stats.solver2_stats      = S2.stats;

% individual solver times
stats.totalSolveTime_S1     =  sum(solvetime_all1);
stats.totalSolveTime_S2     =  sum(solvetime_all2);
stats.totalSolveTime_bisect = solveBisecTime;


% store final solution (same order as the sequential solver's decision
% variables, cf. sol_x_it in the main loop)
sol.x = sol_x_it;

solStruct.sol          = sol;
solStruct.stats        = stats;

% store information about sub-solver e.g. for problem size
solStruct.info.solver1 =  S1.info;
solStruct.info.solver2 =  S2.info;

% store problem size explicitly
solStruct.info.probSize_S1.A   = S1.info.sdpsol.conic.size_a;
solStruct.info.probSize_S1.gram = S1.info.gram.Kc;

solStruct.info.probSize_S2.A   = S2.info.sdpsol.conic.size_a;
solStruct.info.probSize_S2.gram = S2.info.gram.Kc;

end
