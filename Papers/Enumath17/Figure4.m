clear all

%
solver = 'fmincon'; % 'granso' 'fmincon'
FIX = 'Area'; % try also 'FirstFace6' 'Area'
scheme = 'NormalCur'; % 'NormalCur' or 'EffAreaCur'

% initial mesh
cmesh = MakeOctahedron;
for i=1:3, cmesh=TriSubdivision(cmesh,'MidPoint'); end
figure, RenderMesh(cmesh)

lambda = 2; % trial and error

v0=0.85; % target reduced volume/isoperimetric ratio
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX);
cmeshp85=cmesh; cmeshp85{1} = Vopt;
figure, RenderMesh(cmeshp85)

v0=0.62; 
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX);
cmeshp62=cmesh; cmeshp62{1} = Vopt;
figure, RenderMesh(cmeshp62)

v0=0.50; 
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX);
cmeshp50=cmesh; cmeshp50{1} = Vopt;
figure, RenderMesh(cmeshp50)