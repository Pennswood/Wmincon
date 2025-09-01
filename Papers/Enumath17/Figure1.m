% Comparison of six (4 PL & 2 SS) methods for solving the g=1 Willmore
% problem. Only results of 2 PL and 1 SS methods are shown in the paper.

% 
% Results may vary as we are dealing with highly nonlinear nonconvex 
% optimization problems, especially so when the initial mesh involves a
% random perturbation.
%

% initial mesh
cmesh = MakeTriTorus(5,9);
cmesh{1} = cmesh{1} + .1*randn(size(cmesh{1}));
figure, RenderMesh(cmesh); drawnow

% HKS
cmesh_HKS = cmesh;
[Vopt] = Wmincon_PL(cmesh_HKS,[],[],'HKS');
cmesh_HKS{1} = Vopt;
figure, RenderMesh(cmesh_HKS)

% Bobenko
cmesh_Bobenko = cmesh;
[Vopt] = Wmincon_PL(cmesh_Bobenko,[],[],'Bobenko','granso');
cmesh_Bobenko{1} = Vopt;
figure, RenderMesh(cmesh_Bobenko)

% % EffAreaCur
% cmesh_EffAreaCur = cmesh;
% [Vopt] = Wmincon_PL(cmesh_EffAreaCur,[],[],'EffAreaCur');
% cmesh_EffAreaCur{1} = Vopt;
% figure, RenderMesh(cmesh_EffAreaCur)

% % NormalCur
% cmesh_NormalCur = cmesh;
% [Vopt] = Wmincon_PL(cmesh_NormalCur,[],[],'NormalCur');
% cmesh_NormalCur{1} = Vopt;
% figure, RenderMesh(cmesh_NormalCur)

% Loop
cmesh_Loop = cmesh;
[Vopt] = Wmincon_SS(cmesh_Loop,[],[],'Loop');
cmesh_Loop{1} = Vopt;
figure, RenderMesh(cmesh_Loop)
for i=1:3, cmesh_Loop=TriSubdivision(cmesh_Loop,'Loop'); end
figure, RenderMesh(cmesh_Loop,1), axis off

% % C2g0
% cmesh_C2g0 = cmesh;
% [Vopt] = Wmincon_SS(cmesh_C2g0,[],[],'C2g0');
% cmesh_C2g0{1} = Vopt;
% figure, RenderMesh(cmesh_C2g0)
% for i=1:3, cmesh_C2g0=TriSubdivision(cmesh_C2g0,'C2g0'); end
% figure, RenderMesh(cmesh_C2g0,1), axis off