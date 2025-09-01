function [A,dA] = A_PL(cmesh)
% A_PL -- Area of a PL surface and its gradient w.r.t. vertex positions
%
%  Usage
%    [A,dA] = A_PL(trimesh)
% 
%  Inputs
%    trimesh      cell of length 3,
%                 trimesh{1}: vertex list, Vx3 array, V = #vertices
%                 trimesh{2}: face list, Fx3 array, F = # faces
%
%  Outputs
%    A            area of the input PL surface
%    dA           gradient of A
%

V = cmesh{1};
F = cmesh{2};
numVerts = length(V);
numFaces = length(F);

A = 0;
dA = zeros(numVerts,3);

for i = 1:numFaces 
    u = V(F(i,2),:) - V(F(i,1),:);
    v = V(F(i,3),:) - V(F(i,1),:);
    A = A+norm(cross(u,v))/2;
    e3 = V(F(i,2),:) - V(F(i,1),:);
    e2 = V(F(i,1),:) - V(F(i,3),:);
    e1 = V(F(i,3),:) - V(F(i,2),:);
    n_bar23 = cross(e2,e3)./norm(cross(e2,e3));
    %
    dA(F(i,1),:) = dA(F(i,1),:) + cross(n_bar23,e1)/2;
    dA(F(i,2),:) = dA(F(i,2),:) + cross(n_bar23,e2)/2;
    dA(F(i,3),:) = dA(F(i,3),:) + cross(n_bar23,e3)/2;
end
end

%
% Copyright (c) 2017 Patrick Brogan, Yilin Yang and Thomas Yu
%