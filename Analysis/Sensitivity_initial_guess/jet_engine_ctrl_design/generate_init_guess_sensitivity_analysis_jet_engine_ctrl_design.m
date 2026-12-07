% *****+*******************************************************************
%
%   Short Description:  Implements the initial guess for control design
%                       problem using a Jet-Engine dynamical system from
%                       [1].
%
%
%   Reference: [1]	I. R. Manchester und J.-J. E. Slotine, „Output-Feedback
%                   Control of Nonlinear Systems using Control Contraction
%                   Metrics and Convex Optimization", 5. Juni 2014, arXiv:
%                   arXiv:1406.1256. doi: 10.48550/arXiv.1406.1256.
%
%   License: GNU GENERAL PUBLIC LICENSE Version 3
%
% *****+*******************************************************************

function x0 = generate_init_guess_sensitivity_analysis_jet_engine_ctrl_design(probStruct)


x = probStruct.x;
u = probStruct.u;
f = probStruct.f;
g = probStruct.g;

V     = probStruct.V;
s1    = probStruct.s1;
s2    = probStruct.s2;
s3    = probStruct.s3;
s4    = probStruct.s4;
kappa = probStruct.kappa;
b     = probStruct.b;


A0 = full(subs( nabla(f,x),[x;u],zeros(3,1)));
B0 = full(subs(nabla(f,u),[x;u],zeros(3,1)));

[K,P] = lqr(A0,B0,eye(2),1);

% initial guess
Vval   = x'*P*x;
kappa0 = -K*x;
b0     = 0.1;

x0 = {};

V00 = Vval;
s10 = (x'*x)^2;
s20 = x'*x;
s30 = x'*x;
s40 = x'*x;

x0{end+1} = casos.PD([V00;s10;s20;s30;s40;kappa0;b0]);

V00 = x'*x;
s10 = x'*x;
s20 = x'*x;
s30 = x'*x;
s40 = x'*x;

x0{end+1} = casos.PD([V00;s10;s20;s30;s40;kappa0;b0]);

x0{end+1} = casos.PD([V00^2;s10^2;s20^2;s30^2;s40^2;kappa0^2;b0^2]);

V01     = casos.PD(V.sparsity,ones(V.nnz,1));
s101    = casos.PD(s1.sparsity,ones(s1.nnz,1));
s201    = casos.PD(s2.sparsity,ones(s2.nnz,1));
s301    = casos.PD(s3.sparsity,ones(s3.nnz,1));
s401    = casos.PD(s4.sparsity,ones(s4.nnz,1));
kappa01 = casos.PD(kappa.sparsity,ones(kappa.nnz,1));
b01     = casos.PD(b.sparsity,ones(b.nnz,1));

x0{end+1} = casos.PD([V01;s101;s201;s301;s401;kappa01;b01]);

V02     = casos.PD(V.sparsity,rand(V.nnz,1));
s102    = casos.PD(s1.sparsity,rand(s1.nnz,1));
s202    = casos.PD(s2.sparsity,rand(s2.nnz,1));
s302    = casos.PD(s3.sparsity,rand(s3.nnz,1));
s402    = casos.PD(s4.sparsity,rand(s4.nnz,1));
kappa02 = casos.PD(kappa.sparsity,rand(kappa.nnz,1));
b02     = casos.PD(b.sparsity,rand(b.nnz,1));

x0{end+1} = casos.PD([V02;s102;s202;s302;s402;kappa02;b02]);

V03     = casos.PD(V.sparsity,randn(V.nnz,1));
s103    = casos.PD(s1.sparsity,randn(s1.nnz,1));
s203    = casos.PD(s2.sparsity,randn(s2.nnz,1));
s303    = casos.PD(s3.sparsity,randn(s3.nnz,1));
s403    = casos.PD(s4.sparsity,randn(s4.nnz,1));
kappa03 = casos.PD(kappa.sparsity,randn(kappa.nnz,1));
b03     = casos.PD(b.sparsity,randn(b.nnz,1));

x0{end+1} = casos.PD([V03;s103;s203;s303;s403;kappa03;b03]);

x0{end+1} = casos.PD([1;1;1;1;1;1;1]);

x0{end+1} = casos.PD([g;s10;s20;s30;s40;kappa0;b0]);

x0{end+1} = -casos.PD([V00;s10;s20;s30;s40;kappa0;b0]);


end
