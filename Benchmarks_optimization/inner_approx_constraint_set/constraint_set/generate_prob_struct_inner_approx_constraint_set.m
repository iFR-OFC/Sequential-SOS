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
box = -(1*x-xmin).*(xmax-1*x); 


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



cost = dot(box-h,box-h);

g = [box;obs];

% SOS multiplier
s = casos.PS.sym('s',monomials(x,0:1),[length(g) 1]);


% fill structure
probStruct.x    = x;        % indeterminates
probStruct.g    = g;        % constraint set
probStruct.h    = h;        % inner approximation function
probStruct.s    = s;        % multiplier
probStruct.cost = cost;     % cost
probStruct.xmax = xmax;
probStruct.xmin = xmin;
probStruct.Name = 'Constraint-set';    % Name of example

end
