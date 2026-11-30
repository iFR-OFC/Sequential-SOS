
import casos.toolboxes.sosopt.*
clc
clear
close all


rng(10)
% system states
x = casos.Indeterminates('x',2,1);


xmax = [10;10];
xmin = -xmax;
% box = -(1*x-xmin).*(xmax-1*x); % g1 <= 0;

n = 2;
 box = (x(1)^2/xmax(1)^2)^(n/2) + (x(2)^2/xmax(2)^2)^(n/2)  - 1;


Q = eye(2)*4;

obs = [];
nObs = 5;
for k = 1:nObs
    a = -8;
    b = 8;
    xc = (b-a).*rand(2,1) + a;
    obs = [obs; -((1*x-xc)'*Q*(1*x-xc)-1)];

end

for kk = 1:nObs


% safe set function
maxh = 4;[2;4;5;6;7];


for K = 1:length(maxh)
    h = casos.PS.sym('h',monomials(x,0:maxh(K)));


    % a = -10;
    % b = 10;
    % nSamples = 1000;
    % samples = (b-a).*rand(2,nSamples) + a;
    % 
    % cost = 0;
    % for k = 1:nSamples
    %     cost = cost + subs(h,x,samples(:,1));
    % end
    % cost = dot(box-h,box-h);
    % cost = int((box-h)^2,x,[-10 10]);
    cost = pnorm2(box-h);
     cost = dot(box-h,box-h);
    g = [box;obs(1:kk)];

    % g = box;

    % SOS multiplier
    if ~isempty(g) 
        s = casos.PS.sym('s',monomials(x,0:2),[length(g) 1]);
    else
        s = [];
    end

    % multiplier for monotonicty growth
    s0 = casos.PS.sym('s0',monomials(x,0:1),'gram');





h_sym = casos.PS.sym('h_sym',sparsity(h));


% initial guess for Coordinate-descent
h_star0 = x'*eye(2)*10000*x-1;
% pcontour(h_star0,0,[-1 1 -1 1],'b--')
h_star = h_star0;

%% Compute inner-estimate

disp('=========================================================')
disp('Build solver...')
tic

% define SOS feasibility to compute multiplier
sos = struct('x',s, ...
             'g',s*h_sym - g, ...
             'p',h_sym);

% states + constraint are SOS cones
opts.Kx.sos = length(g); 
opts.Kx.lin = 0; 
opts.Kc.sos = length(g);

% ignore infeasibility
opts.error_on_fail = false;

% solve by relaxation to SDP
S1 = casos.sossol('S1','mosek',sos,opts);

if ~isempty(g)
    s_sym = casos.PS.sym('s_sym',sparsity(s(1)),[length(g) 1]);
else
    s_sym = [];
end

% define SOS feasibility
sos2 = struct('x',[h;s0], ...
              'g',[s_sym*h - g;],... %                   s0*h_sym - h ], ...
              'p',[s_sym;h_sym]);

opts = [];




sos2 = struct('x',h, ...
    'f', cost,...
    'g',s_sym*h - g, ...
    'p',s_sym);

% states + constraint are SOS cones
opts.Kx.lin = 1;
% opts.Kx.sos = 1;
opts.Kc.sos = length(g);

% ignore infeasibility
opts.error_on_fail = false;

% solve by relaxation to SDP
S2 = casos.sossol('S2','mosek',sos2,opts);
tbuild = toc;


disp('Finished building solver!')
disp('=========================================================')
disp('Start iteration...')

itermax = 100;

for iter = 1:itermax

   %% solve s-step
   sol1 = S1('p',h_star);
    
   % check solution
    switch (S1.stats.UNIFIED_RETURN_STATUS)
        case 'SOLVER_RET_SUCCESS'
              disp(['s step feasible in ' num2str(iter) '/' num2str(itermax) ] )
        case {'SOLVER_RET_INFEASIBLE' 'SOLVER_RET_NAN'} 
            disp(['s step infeasible in ' num2str(iter) '/' num2str(itermax) ] )
             break
        otherwise
            disp(['s step infeasible in ' num2str(iter) '/' num2str(itermax) ] )
            break
    end
    
    %% solve h-step
    sol2 = S2('p',[sol1.x]);
    
    % check solution
    switch (S2.stats.UNIFIED_RETURN_STATUS)
        case 'SOLVER_RET_SUCCESS'
             h_star = sol2.x(1);
          
              disp(['h step feasible in ' num2str(iter) '/' num2str(itermax) ] )
        case {'SOLVER_RET_INFEASIBLE' 'SOLVER_RET_NAN'}
            disp(['h step infeasible in ' num2str(iter) '/' num2str(itermax) ] )
            break
        otherwise
            disp(['h step infeasible in ' num2str(iter) '/' num2str(itermax) ] )
            break
    end
end
tIter(K) = toc-tbuild;
ITER(K) = iter;
disp('=========================================================')
disp('Finished iteration')
disp(['Build time: ' num2str(tbuild) ' s' ])
disp(['Iteration time: ' num2str(tIter) ' s' ])
disp('_________________________________________________________')
disp(['Total time: ' num2str(tIter+tbuild) ' s' ])


% if K == 1
%     color = 'g';
% else
%     color = 'b';
% 
% end
% 
figure(kk*K)
pcontour(h_star0,0,[-1 1 -1 1]*1.1*max(xmax),'b--')
hold on
pcontour(h_star,0,[-1 1 -1 1 ]*1.1*max(xmax))
hold on
% plotBoxCon([1 2],xmax,xmin)

for k_plot = 1:kk
    pcontour(obs(k_plot),0,[-1 1 -1 1 ]*1.1*max(xmax),'k');
end

end
end
