% *****+*******************************************************************
%
%   Short Description:  Implements the problem struct for the inner
%                       approximation of a constraint set with a box and
%                       randomly generated obstacles.
%
%   License: GNU GENERAL PUBLIC LICENSE Version 3
%
% *****+*******************************************************************

function [probStruct] = generate_prob_struct_inner_approx_constraint_set(nx,nObs,degh)

rng(10)

% system states
x = casos.Indeterminates('x',nx,1);


xmax = 10*ones(nx,1);
xmin = -xmax;
% box = -(1*x-xmin).*(xmax-1*x); 

% state constraint
n = 2;

box = 0;
for k = 1:nx
box = box + (x(k)^2/xmax(k)^2)^(n/2);
end

box = box - 1;

Q = eye(nx)*2;

obs = [];
for k = 1:nObs
    a = -8;
    b = 8;
    xc = (b-a).*rand(nx,1) + a;
    obs = [obs; -((1*x-xc)'*Q*(1*x-xc)-1)];

end

% safe set function
h = casos.PS.sym('h',monomials(x,degh));
b = casos.PS.sym('b');


cost = dot(box-(h-b),box-(h-b));
cost = pnorm2(box-(h-b));
g = [box;obs];

% SOS multiplier
s = casos.PS.sym('s',monomials(x,0:2),[length(g) 1]);


% fill structure
probStruct.x    = x;        % indeterminates
probStruct.g    = g;        % constraint set
probStruct.h    = h;        % inner approximation function
probStruct.s    = s;        % multiplier
probStruct.b    = b;        % scalar bound
probStruct.cost = cost;     % cost
probStruct.xmax = xmax;
probStruct.xmin = xmin;
probStruct.Name = 'Constraint-set';    % Name of example

end
