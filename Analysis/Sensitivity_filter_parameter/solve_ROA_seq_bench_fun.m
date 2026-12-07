function [solStruct] = solve_ROA_seq_bench_fun(probStruct,commonOpts,x0,hess_est_method)

% de-pack for better readability
x       = probStruct.x;
f       = probStruct.f;
g       = probStruct.g;
s1      = probStruct.s1;
V       = probStruct.V;
b       = probStruct.b;

% enforce positivity
l = 1e-6*(x'*x);


%% setup solver

% options
opts                              = struct('sossol',commonOpts.solver);
opts.max_iter                     = commonOpts.maxiter;
opts.max_time                     = commonOpts.maxSolveTime;
opts.almost_opt_count             = commonOpts.almost_opt_count;
opts.filter_struct.s_theta = commonOpts.filter_struct.s_theta;       
opts.filter_struct.s_phi = commonOpts.filter_struct.s_phi; 
opts.filter_struct.gamma_theta = commonOpts.filter_struct.gamma_theta;
opts.filter_struct.gamma_phi = commonOpts.filter_struct.gamma_phi ; 
opts.filter_struct.delta = commonOpts.filter_struct.delta;       
opts.filter_struct.eta = commonOpts.filter_struct.eta;    
     

  

if  strcmpi(commonOpts.solver,'mosek')

    opts.sossol_options.sdpsol_options.mosek_param = commonOpts.sdp_solver_opts.mosek_param;
    opts.sossol_options.sdpsol_options.mosek_echo  = commonOpts.sdp_solver_opts.mosek_echo;

elseif strcmpi(commonOpts.solver,'clarabel')

    opts.sossol_options.sdpsol_options.clarabel = commonOpts.sdp_solver_opts;

elseif strcmpi(commonOpts.solver,'scs')

    opts.sossol_options.sdpsol_options.scs = commonOpts.sdp_solver_opts;

end

opts.hessian_approx               = hess_est_method;
opts.sossol_options.grambasis_reduction = commonOpts.grambasis_reduction;

% cost
cost = dot(g-(V-b),g-(V-b)) ;

sos = struct('x',[V; s1],... % decision variables
    'f',cost, ...            % cost
    'p',[]);                 % parameter

% SOS constraints
sos.('g') = [
             s1;
             V-l;
             s1*(V-b)-nabla(V,x)*f-l
            ];

% states + constraint cones
opts.Kx                           = struct('lin', length(sos.x));
opts.Kc                           = struct('sos', length(sos.g));
opts.tolerance_opt                = commonOpts.tolerance_opt;

% setup solver
S = casos.nlsossol('S1','sequential',sos,opts);

% solve problem
sol = S('x0' ,x0);

% store output
solStruct.sol   = sol;
solStruct.stats = S.stats;
solStruct.info  = S.info;

end
