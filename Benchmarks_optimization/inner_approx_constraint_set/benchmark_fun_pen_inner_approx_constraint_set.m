function [solStruct] = benchmark_fun_pen_inner_approx_constraint_set(probStruct,commonOpts,x0)

% de-pack for better readability
x       = probStruct.x;
b       = probStruct.b;
g       = probStruct.g;
s       = probStruct.s;
h       = probStruct.h;
cost    = probStruct.cost;


%% setup solver

% options
opts.sdpsol_options.penlab.max_outer_iter    = commonOpts.maxiter;
opts.sdpsol_options.penlab.max_solve_time    = commonOpts.maxSolveTime;
opts.sdpsol_options.error_on_fail            = false; % we want to do our own check
opts.sdpsol_options.penlab.outlev            = commonOpts.penlab.outlev;
opts.representation                          = commonOpts.penlab.representation;

% cost
sos = struct('x',[h; s;b],... % decision variables
    'f',cost, ...            % cost
    'p',[]);                 % parameter

% SOS constraints
sos.('g') = [
             b - 1e-6;
             s;
             s*(h-b) - g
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
solStruct.sol = sol;
solStruct.stats = S.stats;
solStruct.info = S.info;
solStruct.stats.buildtime = buildtime;

end
