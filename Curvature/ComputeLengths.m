function [edgelengths,EI] = ComputeLengths(trimesh)
% ComputeAngles -- Compute the angles of all the faces of a triangle mesh
%  Usage
%    angles = ComputeAngles(trimesh)
%  Inputs
%    trimesh   a cell of length 3,
%               trimesh{1}: vertex list, Vx3 array, V = #vertices
%               trimesh{2}: face list, Fx3 array, F = # faces
%               trimesh{3}: neighbor lists     
%  Outputs
%    edges      sparse upper-triangular ExE array, E = #edges, containing
%               the euclidean length of each edge
%

JL=trimesh{1}; FL=trimesh{2}; NL=trimesh{3};
nv=length(JL); nf=length(FL); ns=size(FL,2);

EI=GetEdgeLists(FL,nv); EL=EI{1}; % get edge list
ne=length(EL); % number of edges

edgelengths = sparse([]);
for e=1:ne  % compute edge length
    edgevect=(JL(EL(e,1),:,1)-JL(EL(e,2),:,1));
    edgelengths(EL(e,1),EL(e,2))=norm(edgevect);
end

% 
% Copyright (c) 2005. Matthew Ferrara and Thomas P.Y. Yu
% 