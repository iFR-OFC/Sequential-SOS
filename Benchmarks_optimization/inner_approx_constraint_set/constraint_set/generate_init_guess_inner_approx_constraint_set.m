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
s = probStruct.s;

h0 = x'*eye(length(x))*10000*x-1;

s_sparsity = sparsity(s);
s0 = casos.PD(s_sparsity, ones(s_sparsity.nnz,1));


b0 = 0.1;
% h0 = x'*x;
s0 = ones(length(s),1)*(x'*x);
x0 = casos.PD([h0;s0;b0]);

end
