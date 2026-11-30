% *****+*******************************************************************
%
%   Short Description:  Implements the initial guess for the inner
%                       approximation of a constraint set problem.
%
%   License: GNU GENERAL PUBLIC LICENSE Version 3
%
% *****+*******************************************************************

function x0 = generate_init_guess_inner_approx_constraint_set(probStruct)

x = probStruct.x;
h = probStruct.h;
s = probStruct.s;

% initial guess for Coordinate-descent
h0 = x'*eye(length(x))*10*x-1;

s_sparsity = sparsity(s);
s0 = casos.PD(s_sparsity, ones(s_sparsity.nnz,1));

x0 = casos.PD([h0;s0]);

end
