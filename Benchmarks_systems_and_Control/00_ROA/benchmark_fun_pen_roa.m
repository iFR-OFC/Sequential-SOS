function [solStruct] = benchmark_fun_pen_roa(probStruct,commonOpts,x0)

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
opts.sdpsol_options.penlab.max_outer_iter    = commonOpts.maxiter;
opts.sdpsol_options.penlab.max_solve_time    = commonOpts.maxSolveTime;
opts.sdpsol_options.error_on_fail            = false; % we want to do our own check
opts.sdpsol_options.penlab.outlev            = commonOpts.penlab.outlev;
opts.representation                          = commonOpts.penlab.representation;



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


% setup solver
startBuildTime =tic;
S = casos.nlsossol('S1','penlab',sos,opts);
buildtime = toc(startBuildTime);

% solve problem
% Remark: PENLAB frequently has some ill-condition problems. This supresses
% the warning only locally!
ws = warning('off','MATLAB:nearlySingularMatrix');
sol = S('x0' ,x0);
warning(ws);

% store output
solStruct.sol   = sol;
solStruct.stats = S.stats;
solStruct.info  = S.info;
solStruct.stats.buildtime = buildtime;

end
