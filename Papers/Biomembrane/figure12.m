clear all

%
solver = 'fmincon'; 
scheme = 'NormalCur'; % Only 'NormalCur' or 'EffAreaCur' work 

% initial mesh
cmesh = MakeOctahedron;
for i=1:3, cmesh=TriSubdivision(cmesh,'MidPoint'); end
figure, RenderMesh(cmesh), drawnow

lambda = 2; % parameter for harmonic energy penalization

v0=0.85; % target reduced volume/isoperimetric ratio
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda);
cmeshp85=cmesh; cmeshp85{1} = Vopt;
figure, RenderMesh(cmeshp85), drawnow

v0=0.62; 
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda);
cmeshp62=cmesh; cmeshp62{1} = Vopt;
figure, RenderMesh(cmeshp62), drawnow

v0=0.50; 
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda);
cmeshp50=cmesh; cmeshp50{1} = Vopt;
figure, RenderMesh(cmeshp50), drawnow

m=Precompute_PL(cmesh);
[A_PL(m), HE_PL(m)/2]
m=Precompute_PL(cmeshp85);
[W_PL(m,scheme), A_PL(m), HE_PL(m)/2]
m=Precompute_PL(cmeshp62);
[W_PL(m,scheme), A_PL(m), HE_PL(m)/2]
m=Precompute_PL(cmeshp50);
[W_PL(m,scheme), A_PL(m), HE_PL(m)/2]