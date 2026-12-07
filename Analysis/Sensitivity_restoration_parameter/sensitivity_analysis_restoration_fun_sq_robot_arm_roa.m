%--------------------------------------------------------------------------
%
%   Short Description:  Calculate an inner-estimate of the
%                       region-of-attraction for the N-link robot arm
%                       using sequential SOS.
%
%
%   Reference:  T. Cunis and J. Olucak,
%   "CaΣoS: A nonlinear sum-of-squares optimization suite⋆,"
%    2025 American Control Conference (ACC), Denver, CO,
%    USA, 2025, pp. 1659-1666, doi: 10.23919/ACC63710.2025.11107794.
%
%   License: GNU GENERAL PUBLIC LICENSE Version 3
%--------------------------------------------------------------------------

function [solStruct] = sensitivity_analysis_restoration_fun_sq_robot_arm_roa(probStruct,commonOpts,x0,hess_est_method)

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


commonOpts.sigma_max;

opts.feasibility_restoration = commonOpts.feasibility_restoration;
opts.sigma_min = commonOpts.sigma_min;
opts.sigma_max = commonOpts.sigma_max;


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

% cost: squared distance of V to the safe set (no level-set shift)
cost = dot(g-V,g-V) ;

sos = struct('x',[V; s1],... % decision variables
    'f',cost, ...            % cost
    'p',[]);                 % parameter

% SOS constraints
sos.('g') = [
             V-l;
             s1;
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
