function mesh = MakeDoubleSphereS4Genus2()
outer = MakeTetrahedron(0);
%insert two vertices to each edge
for i = 1:3
    for j = i+1:4
        v1 = outer{1}(i,:);
        v2 = outer{1}(j,:);        
        outer{1} = [outer{1}; 2/3*v1+1/3*v2; 1/3*v1+2/3*v2];
    end
end

%insert the center of each face
for i = 1:4
    % indices of three vertices
    fl = outer{2}(i,:);
    v1 = outer{1}(fl(1),:);    
    v2 = outer{1}(fl(2),:);
    v3 = outer{1}(fl(3),:);
    outer{1} = [outer{1}; 1/3*v1+1/3*v2+1/3*v3];
end

outer{2} = [FaceList([1 2 3 5 6 7 8 11 12 17]);...
    FaceList([2 1 4 6 5 13 14 9 10 18]);...
    FaceList([3 2 4 12 11 15 16 13 14 19]);...
    FaceList([1 3 4 7 8 9 10 15 16 20])];
    
% outer{2} = [1 5 7; 5 6 17; 5 17 7; 7 17 8; 6 2 11; 6 11 17; 11 12 17; 12 8 17; 8 12 3;...
%             1 9 5; 9 10 18; 9 18 5; 5 18 6; 10 4 14; 10 14 18; 14 13 18; 13 6 18; 6 13 2; ...
%             2 13 11; 13 14 19; 11 13 19; 11 19 12; 4 16 14; 14 16 19; 16 15 19; 15 12 19; 12 15 3;...            
%             1 7 9; 7 8 20; 7 20 9; 9 20 10; 8 3 15; 8 15 20; 15 16 20; 16 10 20; 10 16 4];        
outer{3} = FindNeighbors(outer{2}, size(outer{1},1));

outer{1} = normr(outer{1});

NL = cell(1,3);
I = cell(1,3);
J = cell(1,3);

for i=1:3
    % find the adjacent vertices (neighbor list) of 1, 2 and 3
    NL{i} = outer{3}{i}-3;
    % find indices of faces which have vertices 1, 2 or 3
    [I{i},J{i}] = find(outer{2}==i);
end

% remove all faces with vertex 1, 2 or 3
outer{2}([I{1}' I{2}' I{3}'],:) = [];
outer{2} = outer{2} - 3;
outer{1}([1 2 3],:) = [];

mesh = ConnectDoubleSpheres(outer,NL);
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));


function FL = FaceList(VL)
% Each edge of a triangle is divided into three. Form the facelist of all
% new triangles
FL = [VL(1) VL(4) VL(6); VL(4) VL(5) VL(10); VL(4) VL(10) VL(6);
    VL(6) VL(10) VL(7); VL(5) VL(2) VL(8); VL(5) VL(8) VL(10);
    VL(8) VL(9) VL(10); VL(10) VL(9) VL(7); VL(7) VL(9) VL(3)];