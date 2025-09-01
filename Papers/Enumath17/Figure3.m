clear all

% initial mesh
mn=[10,16]; 
cmesh = MakeTriTorus(mn(1),mn(2),1,3,true);
% cmesh{1} = cmesh{1} + .1*randn(size(cmesh{1}));
FIX = 'Area'; % 'Area' or 'FirstFace6'
solver = 'fmincon';

% EffAreaCur, no regularization
scheme = 'EffAreaCur';
cmesh_EffAreaCur = cmesh;
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,solver,[],FIX);
cmesh_EffAreaCur{1} = Vopt;
figure, RenderMesh(cmesh_EffAreaCur)

% EffAreaCur, with regularization (lambda=1/2)
cmesh_EffAreaCur = cmesh;
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,solver,1/2,FIX);
cmesh_EffAreaCur{1} = Vopt;
figure, RenderMesh(cmesh_EffAreaCur)

% NormalCur, no regularization
scheme = 'NormalCur';
cmesh_NormalCur = cmesh;
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,solver,[],FIX);
cmesh_NormalCur{1} = Vopt;
figure, RenderMesh(cmesh_NormalCur)

% NormalCur, with regularization (lambda=1/2)
cmesh_NormalCur = cmesh;
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,solver,1/2,FIX);
cmesh_NormalCur{1} = Vopt;
figure, RenderMesh(cmesh_NormalCur)