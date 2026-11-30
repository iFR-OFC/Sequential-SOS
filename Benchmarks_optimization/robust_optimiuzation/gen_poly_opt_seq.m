clear
clc

nx    = 6;
nu    = 4;
deg_s = 2;
nh    = 8;
box   = true;

alpha = (1:nh)';
beta  = ones(nh,1);
uidx  = mod((1:nh)' - 1, nu) + 1;

deg_hx = 2;
deg_gx = 2;
pert_h = 0.1;
pert_g = 0.1;
seed   = 10;
rng(seed);

x = casos.Indeterminates('x', nx);

u = casos.PS.sym('u', nu);

s = cell(nh, 1);
for k = 1:nh
    s{k} = casos.PS.sym(['s', num2str(k)], monomials(x, 0:deg_s));
end

mx_h = monomials(x, 0:deg_hx);
mx_g = monomials(x, 0:deg_gx);

h = cell(nh, 1);
g = cell(nh, 1);
for k = 1:nh
    h{k} = (x'*x)*u(uidx(k)) - beta(k)*(u'*u) - 1 ...
         + casos.PD(mx_h, pert_h*randn(mx_h.nnz, 1));

    g{k} = x'*x + u'*u - alpha(k) ...
         + casos.PD(mx_g, pert_g*randn(mx_g.nnz, 1));
end

c = ones(nu, 1);
P = eye(nu);

cost = 1/2*u'*P*u + c'*u;

x_dec = [];
sos_g = [];
for k = 1:nh
    x_dec = [x_dec; s{k}];
    sos_g = [sos_g; s{k}; s{k}*(h{k}*(u'*u)) - g{k}*(u'*u)];
end


x_dec = [x_dec; u];

if box
    for i = 1:nu
        sos_g = [sos_g; 1 - 1*u(i); 1*u(i) + 1];
    end
end

sos = struct('x', x_dec, 'f', cost, 'p', []);
sos.('g') = sos_g;

opts = struct('sossol', 'mosek');
opts.Kx = struct('lin', length(sos.x));
opts.Kc = struct('sos', length(sos.g));
opts.sossol_options.newton_solver = [];

S = casos.nlsossol('S1', 'sequential', sos, opts);

if deg_s >= 2
    s0 = 1 + x'*x;
else
    s0 = 1;
end
x0 = [];
for k = 1:nh
    x0 = [x0; s0];
end
x0 = [x0; ones(nu, 1)];

sol = S('x0', x0);
sol.f
sol.x
disp('optimal u:');
disp(sol.x(end-nu+1:end));
S.info.sossol_convex.sdpsol.conic.size_a