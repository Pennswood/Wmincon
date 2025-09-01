clear all

% initial mesh
cmesh = MakeOctahedron;
for i=1:3, cmesh=TriSubdivision(cmesh,'MidPoint'); end
cmesh{1} = cmesh{1}+0.01*randn(size(cmesh{1}));

v0=0.85; % target reduced volume
% v0=0.62;
% v0=0.50;
% v0 = 0.20;

scheme = 'EffAreaCur'; % try: 'HKS' 'NormalCur' 'EffAreaCur' 'MDSB' 'Bobenko'
%
FIX = 'Area'; % try also 'FirstFace6' 'Area'
solver = 'fmincon'; % 'granso' 'fmincon'

lambda = 2; % trial and error
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX);
cmesh{1} = Vopt;
% then penalize less using the last result as the initial guess
NumDePenalization=0;
for i=1:NumDePenalization,
    lambda = lambda/2;
    [Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX');
    cmesh{1} = Vopt;
end

figure,
RenderMesh(cmesh)

% check the Lagrange multiplier condition using svd
[W,dW]=W_PL(Precompute_PL(cmesh),scheme);
[A,dA]=A_PL(Precompute_PL(cmesh));
[V,dV]=V_PL(Precompute_PL(cmesh));
[E,dE]=HE_PL(Precompute_PL(cmesh));
svd([dW(:)+lambda*dE(:) dA(:) dV(:)])
