function x0 = generate_initGuess_Aircraft(probStruct)

f = probStruct.f;
x = probStruct.x;
V = probStruct.V;
g = probStruct.g;

s1 = probStruct.s1;
A_cl = subs(nabla(f,x),x,zeros(4,1));


P = lyap(full(A_cl)',eye(4)*0.1);

Vval = x'*P*x;

%% initial guess

x0 = {};

% 1.) simple, but feasible
V00 = Vval;
s100 = (x'*x);

x0{end+1} = casos.PD([V00;s100]);

% % 2.) simple, but feasible
% V00 = x'*x;
% s100 = (x'*x);
% 
% x0{end+1} = casos.PD([V00;s100]);





end