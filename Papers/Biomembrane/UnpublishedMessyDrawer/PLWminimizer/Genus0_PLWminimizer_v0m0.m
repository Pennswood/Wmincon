clear all

% initial mesh
cmesh = MakeOctahedron;
Level = 3; %
for i=1:Level, cmesh=TriSubdivision(cmesh,'MidPoint'); end
% rng(0)
% cmesh{1} = cmesh{1}+0.01*randn(size(cmesh{1}));
% 
% red-blood cell (Doesn't work at level 3 (fails feasibility), but ok at
% level 4)
% v0 = 0.6; m0 = 1.05; 
% % triangular red-blood cell (works -- but does not seem to look as
%                              triangular as what we saw in the SS methods)
% v0 = 0.5; m0 = 1.05;
% stomatocyte
% v0 = 0.6; m0 = 0.6;
% % stomatocyte
%v0 = 0.8; m0 = 0.8;
% % asymmetric ellipsoid (works!)
% v0 = 0.8; m0 = 1.1;
% % pear (works!)
v0 = 0.8; m0 = 1.2;
% % 6-armed.
% v0 = 0.3; m0 = 2.15;
% % 3-armed with self intersection
% v0 = 0.4; m0 = 1.1;
% 5-armed (or 4-armed (initial: round sphere) or 3 armed (initial: squished tetra))
% v0 = 0.4; m0 = 1.8;
% H-shape
% v0 = 0.45; m0=1.83;

scheme = 'EffAreaCur'; % try: 'Centroid' 'NormalCur' 'EffAreaCur' 'Voronoi' 'Bobenko'
%
FIX = 'Area'; 
solver = 'fmincon'; % 'granso' 'fmincon'

lambda = 10; % trial and error
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX);
cmesh{1} = Vopt;

figure, RenderMesh(cmesh)

% check the Lagrange multiplier condition using svd
[W,dW]=W_PL(Precompute_PL(cmesh),scheme);
[A,dA]=A_PL(Precompute_PL(cmesh));
[V,dV]=V_PL(Precompute_PL(cmesh));
[M,dM]=M_PL(Precompute_PL(cmesh),'Vertex');
[E,dE]=HE_PL(Precompute_PL(cmesh));
svd([dW(:)+lambda*dE(:) dA(:) dV(:) dM(:)])
v0m0 = [V/((4*pi/3)*(A/4/pi)^(3/2)), M/(4*pi*(A/4/pi)^(1/2))]
