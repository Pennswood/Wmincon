clear all

% (a) initial mesh
mn=[28 28];
cmesh = MakeTriTorus(mn(1),mn(2),1,3,true); % square conformal structure 
                                            % imposed on the base complex
FIX = 'Area'; 
solver = 'fmincon';
figure, RenderMesh(cmesh), drawnow

scheme = 'EffAreaCur';
% (b) EffAreaCur, with regularization (lambda=1/2), E based on square c.s.
cmesh_EffAreaCur1 = cmesh;
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,solver,1/2,FIX);
cmesh_EffAreaCur1{1} = Vopt;
figure, RenderMesh(cmesh_EffAreaCur1), drawnow

% (c) EffAreaCur, with regularization (lambda=1/2), E based on 60 degs c.s.
V = cmesh{1};
cmesh = MakeTriTorus(mn(1),mn(2),1,3); % default 60 degs conformal structure 
                                       % imposed on the base complex
cmesh{1} = V;
cmesh_EffAreaCur2 = cmesh;
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,solver,1/2,FIX);
cmesh_EffAreaCur2{1} = Vopt;
figure, RenderMesh(cmesh_EffAreaCur2), drawnow

% (d) EffAreaCur, with regularization (lambda=1/2), E based on square c.s.
% and a reduced volume constraint v0=0.8
cmesh = MakeTriTorus(mn(1),mn(2),1,3,true);
cmesh_EffAreaCur1_v0 = cmesh;
v0=0.8;
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,1/2,FIX);
cmesh_EffAreaCur1_v0{1} = Vopt;
figure, RenderMesh(cmesh_EffAreaCur1_v0), drawnow

C=Precompute_PL(cmesh_EffAreaCur1);
[W_PL_EffAreaCur(C) A_PL(C) HE_PL(C)/2]
C=Precompute_PL(cmesh_EffAreaCur1_v0);
[W_PL_EffAreaCur(C) A_PL(C) HE_PL(C)/2]
C=Precompute_PL(cmesh_EffAreaCur2);
[W_PL_EffAreaCur(C) A_PL(C) HE_PL(C)/2]