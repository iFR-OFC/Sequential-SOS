function [solStruct] = benchmark_fun_pen_ctrl_design(probStruct,commonOpts,x0)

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
opts.sdpsol_options.penlab.max_outer_iter    = commonOpts.maxiter;
opts.sdpsol_options.penlab.max_solve_time    = commonOpts.maxSolveTime;
opts.sdpsol_options.error_on_fail            = false; % we want to do our own check
opts.sdpsol_options.penlab.outlev            = commonOpts.penlab.outlev;
opts.representation                          = commonOpts.penlab.representation;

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

% setup solver
startBuildTime = tic;
S = casos.nlsossol('S1','penlab',sos,opts);
buildtime = toc(startBuildTime);

% solve problem
ws = warning('off','MATLAB:nearlySingularMatrix');
sol = S('x0' ,x0);
warning(ws);

% store output
solStruct.sol   = sol;
solStruct.stats = S.stats;
solStruct.info  = S.info;
solStruct.stats.buildtime = buildtime;

end
