function mesh = MakeTriCoarseTwoTetrahedrons()

%% mesh mesh
mesh{1} = [sqrt(3)/2, -1/2, 0; -sqrt(3)/2, -1/2, 0; 0 1 0; 0 0 sqrt(2);...
    0 0 -sqrt(2)];
mesh{2} = [2 1 4; 3 2 4; 1 3 4; 2 3 5; 1 2 5; 3 1 5];
% insert two vertices to each edge
for i = 1:3
    for j = i+1:5
        v1 = mesh{1}(i,:);
        v2 = mesh{1}(j,:);        
        mesh{1} = [mesh{1}; 2/3*v1+1/3*v2; 1/3*v1+2/3*v2];
    end
end
% insert the center of each face
for i = 1:6
    % indices of three vertices
    fl = mesh{2}(i,:);
    v1 = mesh{1}(fl(1),:);    
    v2 = mesh{1}(fl(2),:);
    v3 = mesh{1}(fl(3),:);
    mesh{1} = [mesh{1}; 1/3*v1+1/3*v2+1/3*v3];
end
% define face list
mesh{2} = [FaceList([1 4 2 10 11 6 7 17 16 24]); ...
    FaceList([2 4 3 16 17 14 15 21 20 25]); ...
    FaceList([1 3 4 8 9 10 11 20 21 26]);...
    FaceList([2 3 5 14 15 18 19 22 23 27]);...
    FaceList([1 2 5 6 7 12 13 18 19 28]);...
    FaceList([1 5 3 12 13 8 9 23 22 29])];
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));
mesh{1} = normr(mesh{1});

function FL = FaceList(VL)
% Each edge of a triangle is divided into three. Form the facelist of all
% new triangles
FL = [VL(1) VL(4) VL(6); VL(4) VL(5) VL(10); VL(4) VL(10) VL(6);
    VL(6) VL(10) VL(7); VL(5) VL(2) VL(8); VL(5) VL(8) VL(10);
    VL(8) VL(9) VL(10); VL(10) VL(9) VL(7); VL(7) VL(9) VL(3)];