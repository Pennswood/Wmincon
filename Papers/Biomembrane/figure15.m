clear all
%
solver = 'granso';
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
[A_PL(m), HE_PL(m)/2] % 6.9282    6.9282
m=Precompute_PL(cmeshp85);
[W_PL(m,scheme), A_PL(m), HE_PL(m)/2] % 24.0384    6.9282    6.9952
m=Precompute_PL(cmeshp62);
[W_PL(m,scheme), A_PL(m), HE_PL(m)/2] % 41.5514    6.9282    7.5273
m=Precompute_PL(cmeshp50);
[W_PL(m,scheme), A_PL(m), HE_PL(m)/2] % 51.9747    6.9282    8.0396

clear all

% Loop
scheme = 'Loop';
solver = 'granso'; % snopt and fmincon are capable of breaking the symmetry 
                  % of the initial cmesh, of course we can break the
                  % symmetry ourselves and then 'granso' may work.

% initial mesh
cmesh = MakeOctahedron;
for i=1:3, cmesh=TriSubdivision(cmesh,'MidPoint'); end
figure, RenderMesh(cmesh), drawnow
                
v0=0.85; % target reduced volume/isoperimetric ratio
[Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-9,10^-9,solver);
cmeshp85=cmesh; cmeshp85{1} = Vopt;
figure, RenderMesh(cmeshp85,10)
cmesh_fine = cmeshp85;
for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
hold on, RenderMesh(cmesh_fine,1), drawnow 

v0=0.62; 
[Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-9,10^-9,solver);
cmeshp62=cmesh; cmeshp62{1} = Vopt;
figure, RenderMesh(cmeshp62,10)
cmesh_fine = cmeshp62;
for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
hold on, RenderMesh(cmesh_fine,1), drawnow 

v0=0.50; 
[Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-9,10^-9,solver);
cmeshp50=cmesh; cmeshp50{1} = Vopt;
figure, RenderMesh(cmeshp50,10)
cmesh_fine = cmeshp50;
for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
hold on, RenderMesh(cmesh_fine,1), drawnow 

m=Precompute_SS(cmeshp85,scheme,10^-10,10^-10);
[W1,~,~,~,~,~,~,~]=WAVM_SS(m); W1 % 24.3624
m=Precompute_SS(cmeshp62,scheme,10^-10,10^-10);
[W2,~,~,~,~,~,~,~]=WAVM_SS(m); W2 % 41.4027
m=Precompute_SS(cmeshp50,scheme,10^-10,10^-10);
[W3,~,~,~,~,~,~,~]=WAVM_SS(m); W3 % 50.7330
