function mesh = MakeDoubleSphereD3_Coarse()

%% outer mesh
outer = MakeTriCoarseTwoTetrahedrons;

%%
% the following is equivalent to RemoveVertices.m
%
NL = cell(1,3);
I = cell(1,3);
J = cell(1,3);
for i=1:3
    % find the adjacent vertices (neighbor list) of 1, 2 and 3
    NL{i} = outer{3}{i}-3;
    % find indices of faces which have vertices 1, 2 or 3
    [I{i},J{i}] = find(outer{2}==i);
end
% remove all adjacent faces to removed vertices 
outer{2}([I{1}' I{2}' I{3}'],:) = [];
% update vertex indices in FL
outer{2} = outer{2} - 3;
% remove vertices in VL
outer{1}([1 2 3],:) = [];

%% connect
mesh = ConnectDoubleSpheres(outer,NL);
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));

function FL = FaceList(VL)
% Each edge of a triangle is divided into three. Form the facelist of all
% new triangles
FL = [VL(1) VL(4) VL(6); VL(4) VL(5) VL(10); VL(4) VL(10) VL(6);
    VL(6) VL(10) VL(7); VL(5) VL(2) VL(8); VL(5) VL(8) VL(10);
    VL(8) VL(9) VL(10); VL(10) VL(9) VL(7); VL(7) VL(9) VL(3)];