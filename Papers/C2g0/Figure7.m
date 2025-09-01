clear all
% Choose any one of the two initial meshes below.
% Both initial meshes work well for this problem, suggesting that the basin
% of attraction is quite big.
%

solver = 'fmincon'; % somehow 'granso' doesn't work well.
INITIAL = 'ROUND';

if strcmp(INITIAL,'ROUND')
    % an initial mesh that looks like a round sphere
    cmesh = MakeTetrahedron(3);
    cmesh{1} = normr(cmesh{1});
elseif strcmp(INITIAL,'DOUBLE')
    % create an initial mesh that looks like a double sphere
    cmesh = MakeTetrahedron(1);
    cmesh{1} = normr(cmesh{1});
    cmesh{1}(4,:) = [0 0 -2];
    cmesh = TriSubdivision(cmesh,'Loop');
    cmesh = TriSubdivision(cmesh,'Loop');
end

v0=0.18; m0=[];

% C2g0
[Vopt]= Wmincon_SS(cmesh, v0, m0, 'C2g0', 10^-7, 10^-7, solver);
cmesh_C2g0=cmesh; cmesh_C2g0{1} = Vopt;
% Due to the invagination of the membrane, use the B/W wireframe mode for a 
% more tranparent display.
mode = 10;
figure, RenderMesh(cmesh_C2g0,10); 
for i=1:3, cmesh_C2g0=TriSubdivision(cmesh_C2g0,'C2g0'); end
hold on, RenderMesh(cmesh_C2g0,1)

% Loop
[Vopt]= Wmincon_SS(cmesh, v0, m0, 'Loop', 10^-7, 10^-7, solver);
cmesh_Loop=cmesh; cmesh_Loop{1} = Vopt;
figure, RenderMesh(cmesh_Loop,10); 
for i=1:3, cmesh_Loop=TriSubdivision(cmesh_Loop,'Loop'); end
hold on, RenderMesh(cmesh_Loop,1)
