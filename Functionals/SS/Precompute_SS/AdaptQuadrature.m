function [U, V, quadWeight] = AdaptQuadrature(cmesh, face, scheme, error)
% generate adaptive quadrature points
%
% UV: coordinates of the quadrature points, nx2 array
% quadWeight: according weights for the quadrature points (the seven point
%         Gauss quadrature rule weights * the area of the domain triangles)

load Tri2;
% seven point quadrature rule
a = 2/7-1/21*15^(1/2);
b = 2/7+1/21*15^(1/2);
w1 = 31/240-1/1200*15^(1/2);
w2 = 31/240+1/1200*15^(1/2);

ADAPTIVE = false;
if ADAPTIVE
    Gridsize_all_levels =  AdaptGridSize(cmesh, face, scheme, error);
    maxLevel = length(Gridsize_all_levels);
else
    FINE = 4;
    if FINE == 1
        maxLevel = 30;
        Gridsize_all_levels = ones(maxLevel,1);
        Gridsize_all_levels(1:5) = 8;
        Gridsize_all_levels(6:10) = 5;
        Gridsize_all_levels(11:15) = 2;
        disp('AdaptQuadrature(): Using a fine non-adaptive grid. Set max level to 30 for all faces')
    elseif FINE == 2
        maxLevel = 15;
        Gridsize_all_levels = ones(maxLevel,1);
        Gridsize_all_levels(1:3) = 8;
        Gridsize_all_levels(4:6) = 3;
        Gridsize_all_levels(7:9) = 2;
        disp('AdaptQuadrature(): Using a fine non-adaptive grid. Set max level to 15 for all faces')
    elseif FINE == 3
        maxLevel = 30;
        Gridsize_all_levels = 8*ones(maxLevel,1);
        disp('AdaptQuadrature(): Using a ridicously fine grid for all faces')
    elseif FINE == 4
        maxLevel = 3;
        Gridsize_all_levels = [2 2 2];
        disp('AdaptQuadrature(): Using a coarse non-adaptive grid. Set max level to 3 for all faces')
    elseif FINE == 5
        maxLevel = 0;
        Gridsize_all_levels = [];
        disp('AdaptQuadrature(): Using a 7 pt quadrature rule on the whole reference triangle.')
    end
end

Vertex1 = [];
Vertex2 = [];
Vertex3 = [];
Area_all_levels = [];

% three tris(similar to Tri2{1}, Tri2{3}, Tri2{4}),
% for level = 0, ..., maxLevel-1.
for level = 0:(maxLevel-1)
    for i=[1 3 4]
        % level is 0 based, Gridsize_all_levels is 1 based
        n = Gridsize_all_levels(level+1); 
        mesh = SampleRefTriangle(n, Tri2{i}/2^level);
        v1 = mesh{2}(:,1); v2 = mesh{2}(:,2); v3 = mesh{2}(:,3);
        Vertex1 = [Vertex1; mesh{1}(v1,:)];
        Vertex2 = [Vertex2; mesh{1}(v2,:)];
        Vertex3 = [Vertex3; mesh{1}(v3,:)];
    end
end

% one tri (similar to Tri2{2}) at maxLevel
mesh = SampleRefTriangle(1, Tri2{2}/2^(maxLevel-1));
v1 = mesh{2}(:,1); v2 = mesh{2}(:,2); v3 = mesh{2}(:,3);
Vertex1 = [Vertex1; mesh{1}(v1,:)];
Vertex2 = [Vertex2; mesh{1}(v2,:)];
Vertex3 = [Vertex3; mesh{1}(v3,:)];

UV = [];
UV = [UV; (1/3*Vertex1 + 1/3*Vertex2 + 1/3*Vertex3)];
UV = [UV; (a*Vertex1 + a*Vertex2 + (1-2*a)*Vertex3)];
UV = [UV; (a*Vertex1 + (1-2*a)*Vertex2 +a*Vertex3)];
UV = [UV; ((1-2*a)*Vertex1 + a*Vertex2 + a*Vertex3)];
UV = [UV; (b*Vertex1 + b*Vertex2 + (1-2*b)*Vertex3)];
UV = [UV; (b*Vertex1 + (1-2*b)*Vertex2 +b*Vertex3)];
UV = [UV; ((1-2*b)*Vertex1 + b*Vertex2 + b*Vertex3)];
U = UV(:,1);
V = UV(:,2);

% area of the triangles at all levels
% 0 to maxLevel-1
for level = 0:(maxLevel-1)
    n = Gridsize_all_levels(level+1);
    Area_all_levels = [Area_all_levels; 1/2*1/n^2*(1/(2^(level+1)))^2*ones(3*n^2,1)];
end
% maxLevel
Area_all_levels = [Area_all_levels; 1/2*(1/(2^maxLevel))^2];

quadWeight = [(1-3*w1-3*w2)*Area_all_levels; w1*Area_all_levels; w1*Area_all_levels; w1*Area_all_levels;
    w2*Area_all_levels; w2*Area_all_levels; w2*Area_all_levels];