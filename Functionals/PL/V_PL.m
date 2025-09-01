function [Vol,dVol] = V_PL(cmesh)
% V_PL -- Volume enclosed by a PL surface and its gradient w.r.t. vertex 
%         positions
%
%  Usage
%    [V,dV] = V_PL(trimesh)
% 
%  Inputs
%    trimesh      cell of length 3,
%                 trimesh{1}: vertex list, Vx3 array, V = #vertices
%                 trimesh{2}: face list, Fx3 array, F = # faces
%
%  Outputs
%    V            volume enclosed by the input PL surface
%    dV           gradient of V
%

V = cmesh{1};
F = cmesh{2};
numVerts = length(V);
numFaces = length(F);

triangle_volumes = zeros(numFaces,1);
dVol = zeros(numVerts,3);
for i = 1:numFaces 
    triangle_volumes(i,1) = det([V(F(i,1),:);V(F(i,2),:);V(F(i,3),:)])./6;
    %
    dVol(F(i,1),:) = dVol(F(i,1),:) + cross(V(F(i,2),:),V(F(i,3),:))/6;
    dVol(F(i,2),:) = dVol(F(i,2),:) + cross(V(F(i,3),:),V(F(i,1),:))/6;
    dVol(F(i,3),:) = dVol(F(i,3),:) + cross(V(F(i,1),:),V(F(i,2),:))/6;
end
Vol = sum(triangle_volumes);

end

%
% Copyright (c) 2017 Patrick Brogan, Yilin Yang and Thomas Yu
%