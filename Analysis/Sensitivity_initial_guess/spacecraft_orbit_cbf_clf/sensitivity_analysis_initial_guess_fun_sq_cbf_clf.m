function [solStruct] = sensitivity_analysis_initial_guess_fun_sq_cbf_clf(probStruct,commonOpts,x0,hess_est_method)

% de-pack for better readability
x       = probStruct.x;
u       = probStruct.u;
f       = probStruct.f;
g       = probStruct.g;
V       = probStruct.V;
h       = probStruct.h;
kappa   = probStruct.kappa;
s1      = probStruct.s1;
s2      = probStruct.s2;
s3      = probStruct.s3;
s4      = probStruct.s4;
s5      = probStruct.s5;
gammaV  = probStruct.gammaV;
gammaW  = probStruct.gammaW;
b       = probStruct.b;

umin = probStruct.umin;
umax = probStruct.umax;


%% setup solver

% options
opts                              = struct('sossol',commonOpts.solver);
opts.max_iter                     = commonOpts.maxiter;
opts.max_time                     = commonOpts.maxSolveTime;
opts.con_vio_check                = 'signed-distance';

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
cost = dot(g-(h-b),g-(h-b)) ;

% decision variables (sorted: V,h,s1,s2,s3,s4,s5,kappa,b,gammaW,gammaV)
sos = struct('x',[V;h;s1;s2;s3;s4;s5;kappa;b],... % decision variables
    'f',cost, ...                                  % cost
    'p',[]);                                       % parameter

% SOS constraints
sos.('g') = [
             s1;
             s2;
             s3;
             s4;
             s5;
             V - 1e-6*(x'*x);                                      % CLF positivity
             b - 1e-6;                                             % keep the level set positive
             s1*(h-b) - g;                                         % state constraints
             s2*(h-b) - nabla(h,x)*subs(f,u,kappa) - gammaW*(h-b); % CBF dissipation
             s3*(h-b) + kappa - umin;                              % control constraints
             s4*(h-b) + umax - kappa;
             s5*(h-b) - nabla(V,x)*subs(f,u,kappa) - gammaV*V     % CLF dissipation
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
