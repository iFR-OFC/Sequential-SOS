function [solStruct] = sensitivity_analysis_initial_guess_fun_sq_ctrl_design(probStruct,commonOpts,x0,hess_est_method)

% de-pack for better readability
x       = probStruct.x;
u       = probStruct.u;
f       = probStruct.f;
g       = probStruct.g;
s1      = probStruct.s1;
s2      = probStruct.s2;
s3      = probStruct.s3;
s4      = probStruct.s4;
V       = probStruct.V;
kappa   = probStruct.kappa;
b       = probStruct.b;

l = 1e-6*(x'*x);

umin = probStruct.umin;
umax = probStruct.umax;


%% Setup solver

% options
opts                              = struct('sossol',commonOpts.solver);
opts.max_iter                     = commonOpts.maxiter;
opts.max_time                     = commonOpts.maxSolveTime;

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

sos = struct('x',[V; s1;s2;s3;s4;kappa;b],... % decision variables
    'f',cost, ...                             % cost
    'p',[]);                                  % parameter

% SOS constraints
sos.('g') = [
             s1;
             s2;
             s3;
             s4;
             V-l;
             b - 1e-6;
             s1*(V-b)-nabla(V,x)*subs(f,u,kappa)-l;
             s2*(V-b) + kappa - umin;
             s3*(V-b) + umax - kappa;
             s4*(V-b) -  g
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