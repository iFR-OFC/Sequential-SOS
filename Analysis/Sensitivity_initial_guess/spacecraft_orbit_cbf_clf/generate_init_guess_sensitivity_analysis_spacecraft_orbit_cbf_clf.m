% *****+*******************************************************************
%
%   Short Description:  Implements the initial guess for CBF-CLF problem
%                       using a Spacecraft (orbit) dynamical system from
%                       [1].
%
%
%   Reference: [1]	J. L. Junkins und H. Schaub, Analytical Mechanics of
%                   Space Systems, Second Edition. Reston, VA: American
%                   Institute of Aeronautics and Astronautics, 2009. doi:
%                   10.2514/4.867231.
%
%   License: GNU GENERAL PUBLIC LICENSE Version 3
%
% *****+*******************************************************************

function x0 = generate_init_guess_sensitivity_analysis_spacecraft_orbit_cbf_clf(probStruct)


x     = probStruct.x;
u     = probStruct.u;
f     = probStruct.f;
g     = probStruct.g;

V     = probStruct.V;
h     = probStruct.h;
s1    = probStruct.s1;
s2    = probStruct.s2;
s3    = probStruct.s3;
s4    = probStruct.s4;
s5    = probStruct.s5;
kappa = probStruct.kappa;
b     = probStruct.b;

% trim point
x0trim = [0 0 0 0 0 0]';
u0     = [0,0,0]';

A0 = full(casos.PD(subs(nabla(f,x),[x;u],[x0trim;u0])));
B0 = full(casos.PD(subs(nabla(f,u),[x;u],[x0trim;u0])));

% cost function weights
Q = diag([1, 1, 1, 1, 1 ,1]);
R = eye(3)*1;

% generate an initial guess
[K,P] = lqr(full(A0),full(B0),Q,R);

% initial guess
Vval   = x'*P*x;
h0     = casos.PD(g);
s30    = ones(length(u),1);
s40    = ones(length(u),1);
kappa0 = -K*x;
b0     = 0.8;

x0 = {};

V00 = Vval;
h00 = h0;
s10 = x'*x;
s20 = x'*x;
s50 = x'*x;

x0{end+1} = casos.PD([V00;h00;s10;s20;s30;s40;s50;kappa0;b0]);

V00 = x'*x;
h00 = h0;
s10 = x'*x;
s20 = x'*x;
s50 = x'*x;

x0{end+1} = casos.PD([V00;h00;s10;s20;s30;s40;s50;kappa0;b0]);

x0{end+1} = casos.PD([V00^2;h00^2;s10^2;s20^2;s30.^2;s40.^2;s50^2;kappa0.*kappa0;b0^2]);

V01     = casos.PD(V.sparsity,ones(V.nnz,1));
h01     = casos.PD(h.sparsity,ones(h.nnz,1));
s11     = casos.PD(s1.sparsity,ones(s1.nnz,1));
s21     = casos.PD(s2.sparsity,ones(s2.nnz,1));
s31     = casos.PD(s3.sparsity,ones(s3.nnz,1));
s41     = casos.PD(s4.sparsity,ones(s4.nnz,1));
s51     = casos.PD(s5.sparsity,ones(s5.nnz,1));
kappa01 = casos.PD(kappa.sparsity,ones(kappa.nnz,1));
b01     = casos.PD(b.sparsity,ones(b.nnz,1));

x0{end+1} = casos.PD([V01;h01;s11;s21;s31;s41;s51;kappa01;b01]);

V02     = casos.PD(V.sparsity,rand(V.nnz,1));
h02     = casos.PD(h.sparsity,rand(h.nnz,1));
s12     = casos.PD(s1.sparsity,rand(s1.nnz,1));
s22     = casos.PD(s2.sparsity,rand(s2.nnz,1));
s32     = casos.PD(s3.sparsity,rand(s3.nnz,1));
s42     = casos.PD(s4.sparsity,rand(s4.nnz,1));
s52     = casos.PD(s5.sparsity,rand(s5.nnz,1));
kappa02 = casos.PD(kappa.sparsity,rand(kappa.nnz,1));
b02     = casos.PD(b.sparsity,rand(b.nnz,1));

x0{end+1} = casos.PD([V02;h02;s12;s22;s32;s42;s52;kappa02;b02]);

V03     = casos.PD(V.sparsity,randn(V.nnz,1));
h03     = casos.PD(h.sparsity,randn(h.nnz,1));
s13     = casos.PD(s1.sparsity,randn(s1.nnz,1));
s23     = casos.PD(s2.sparsity,randn(s2.nnz,1));
s33     = casos.PD(s3.sparsity,randn(s3.nnz,1));
s43     = casos.PD(s4.sparsity,randn(s4.nnz,1));
s53     = casos.PD(s5.sparsity,randn(s5.nnz,1));
kappa03 = casos.PD(kappa.sparsity,randn(kappa.nnz,1));
b03     = casos.PD(b.sparsity,randn(b.nnz,1));

x0{end+1} = casos.PD([V03;h03;s13;s23;s33;s43;s53;kappa03;b03]);

x0{end+1} = casos.PD([1;1;1;1;ones(3,1);ones(3,1);1;ones(3,1);1]);

x0{end+1} = casos.PD([g;h00;s10;s20;s30;s40;s50;kappa0;b0]);

x0{end+1} = -casos.PD([V00;h00;s10;s20;s30;s40;s50;kappa0;b0]);


end
