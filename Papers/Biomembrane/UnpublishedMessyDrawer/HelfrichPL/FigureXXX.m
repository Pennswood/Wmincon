clear all
%
solver = 'fmincon'; % 'granso' 'fmincon'
scheme = 'NormalCur'; % 'EffAreaCur', 'NormalCur'

% initial mesh
cmesh = MakeOctahedron;
for i=1:3, cmesh=TriSubdivision(cmesh,'MidPoint'); end
figure, RenderMesh(cmesh)

% Pear (works)
v0 = 0.8; m0=1.2;
% H-shape (sorta works)
% v0 = 0.45; m0=1.83;
% % triangular red-blood cell (works -- but does not seem to look as
%                              triangular as what we saw in the SS methods)
% v0 = 0.5; m0 = 1.05;
% % 3-armed starfish with self intersection
% v0 = 0.4; m0 = 1.1;

lambda = 2; % trial and error
[Vopt] = Wmincon_PL(cmesh,v0,m0,scheme,solver,lambda);
cmeshOpt = cmesh;
cmeshOpt{1} = Vopt;
save PL_MIN cmeshOpt

% cmesh = MakeTetrahedron(3);
% cmesh{1} = normr(cmesh{1}) % + .01*randn(size(cmesh{1}));,FIX);
[Vopt] = Wmincon_SS(cmesh,v0,m0,'Loop',10^-8,10^-8,solver);
cmeshOpt = cmesh;
cmeshOpt{1} = Vopt;
save LOOP_MIN cmeshOpt

% check the Lagrange multiplier condition using svd
[W,dW]=W_PL(Precompute_PL(cmesh),scheme);
[A,dA]=A_PL(Precompute_PL(cmesh));
[V,dV]=V_PL(Precompute_PL(cmesh));
[M,dM]=M_PL(Precompute_PL(cmesh),'Vertex');
[Ms,dM]=M_PL(Precompute_PL(cmesh),'Steiner');
[E,dE]=HE_PL(Precompute_PL(cmesh));
svd([dW(:)+lambda*dE(:) dA(:) dV(:) dM(:)])
v0m0 = [V/((4*pi/3)*(A/4/pi)^(3/2)), M/(4*pi*(A/4/pi)^(1/2)), Ms/(4*pi*(A/4/pi)^(1/2))]
