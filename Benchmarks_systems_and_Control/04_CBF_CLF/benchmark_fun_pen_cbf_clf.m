function [solStruct] = benchmark_fun_pen_cbf_clf(probStruct,commonOpts,x0)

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
opts.sdpsol_options.penlab.max_outer_iter    = commonOpts.maxiter;
opts.sdpsol_options.penlab.max_solve_time    = commonOpts.maxSolveTime;
opts.sdpsol_options.error_on_fail            = false; % we want to do our own check
opts.sdpsol_options.penlab.outlev            = commonOpts.penlab.outlev;
opts.representation                          = commonOpts.penlab.representation;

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

% setup solver
startBuildTime = tic;
S = casos.nlsossol('S1','penlab',sos,opts);
buildtime = toc(startBuildTime);

% solve problem
ws = warning('off','MATLAB:nearlySingularMatrix');
sol = S('x0',x0);
warning(ws);

% store output
solStruct.sol   = sol;
solStruct.stats = S.stats;
solStruct.info  = S.info;
solStruct.stats.buildtime = buildtime;

end
