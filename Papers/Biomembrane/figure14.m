clear all

% Loop
scheme = 'Loop';
solver = 'snopt'; % snopt and fmincon are capable of breaking the symmetry 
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
[W1,~,~,~,~,~,~,~]=WAVM_SS(m); W1 % 16.1584 (fmincon) 16.1591 (granso)
m=Precompute_SS(cmeshp62,scheme,10^-10,10^-10);
[W2,~,~,~,~,~,~,~]=WAVM_SS(m); W2 % 23.9243
m=Precompute_SS(cmeshp50,scheme,10^-10,10^-10);
[W3,~,~,~,~,~,~,~]=WAVM_SS(m); W3 % 25.0546

% a slightly different initial mesh:
cmesh = MakeOctahedron;
cmesh{1}(5:6,:) = cmesh{1}(5:6,:)*.5; % this breaks the full octahedral symmetry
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
[W4,~,~,~,~,~,~,~]=WAVM_SS(m); W4 % 16.1577
m=Precompute_SS(cmeshp62,scheme,10^-10,10^-10);
[W5,~,~,~,~,~,~,~]=WAVM_SS(m); W5 % 23.9241
m=Precompute_SS(cmeshp50,scheme,10^-10,10^-10);
[W6,~,~,~,~,~,~,~]=WAVM_SS(m); W6 % 25.0252

