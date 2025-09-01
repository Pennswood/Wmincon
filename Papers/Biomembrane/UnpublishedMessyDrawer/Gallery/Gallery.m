clear all

solver = 'fmincon'; % 'granso';

cmesh = MakeOctahedron(3); 
cmesh{1} = cmesh{1} + randn(size(cmesh{1}))*.01;
% cmesh{1}([1,3],:) = cmesh{1}([1,3],:)*0;
% for i=1:2, cmesh = TriSubdivision(cmesh,'Loop'); end

% cmesh = MakeTetrahedron(3);
% cmesh{1} = normr(cmesh{1}); cmesh{1} = cmesh{1} + randn(size(cmesh{1}))*.01;

% squished tetrahedron
% cmesh = MakeTetrahedron(0);
% cmesh{1}(4,:) = cmesh{1}(4,:)/2;
% for i=1:4, cmesh = TriSubdivision(cmesh,'C2g0'); end

% v0=0.85; m0=[];
% red-blood cell
% v0 = 0.6; m0 = 1.05;
% % triangular red-blood cell
% v0 = 0.5; m0 = 1.05;
% stomatocyte
% v0 = 0.6; m0 = 0.6;
% % stomatocyte
% v0 = 0.8; m0 = 0.8;
% % asymmetric ellipsoid
% v0 = 0.8; m0 = 1.1;
% % pear
v0 = 0.8; m0 = 1.2;
% % 6-armed.
% v0 = 0.3; m0 = 2.15;
% % 3-armed with self intersection
% v0 = 0.4; m0 = 1.1;
% 5-armed (or 4-armed (initial: round sphere) or 3 armed (initial: squished tetra))
% v0 = 0.4; m0 = 1.8;

% H-shape
% v0 = 0.45; m0=1.83;

% C2g0
% [Vopt]= Wmincon_SS(cmesh, v0, m0, 'C2g0', 10^-8, 10^-8, solver);
% cmesh_C2g0 = cmesh; cmesh_C2g0{1} = Vopt;
% figure, RenderMesh(cmesh_C2g0,0); 
% for i=1:3, cmesh_C2g0=TriSubdivision(cmesh_C2g0,'C2g0'); end
% figure, RenderMesh(cmesh_C2g0,1)

% Loop
[Vopt]= Wmincon_SS(cmesh, v0, m0, 'Loop', 10^-9, 10^-9, solver);
cmesh_Loop=cmesh; cmesh_Loop{1} = Vopt;
figure, RenderMesh(cmesh_Loop,10); 
cmesh_fine = cmesh_Loop;
for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
hold on, RenderMesh(cmesh_fine,1) 

[W,~,~,~,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh_Loop,'Loop',10^-10,10^-10)); W

% PL
% lambda = 2; % parameter for harmonic energy penalization
% scheme = 'NormalCur'; 
% solver = 'granso';
% [Vopt] = Wmincon_PL(cmesh,v0,m0,scheme,solver,lambda);
% cmesh_PL=cmesh; cmesh_PL{1} = Vopt;
% figure, RenderMesh(cmesh_PL), drawnow
% % lambda = .5; % parameter for harmonic energy penalization
% % [Vopt] = Wmincon_PL(cmesh_PL,v0,m0,scheme,solver,lambda);
% % cmesh_PL=cmesh; cmesh_PL{1} = Vopt;
% % figure, RenderMesh(cmesh_PL), drawnow
% [W, dW] = W_PL(Precompute_PL(cmesh_PL),scheme); [W] % 15.5
% [~, dA] = A_PL(Precompute_PL(cmesh_PL),scheme);
% [~, dV] = V_PL(Precompute_PL(cmesh_PL),scheme);
% [~, dM] = M_PL(Precompute_PL(cmesh_PL),'Steiner');
% [~, dHE] = HE_PL(Precompute_PL(cmesh_PL));
% svd([dW(:)+lambda*dHE(:), dA(:), dV(:), dM(:)])
