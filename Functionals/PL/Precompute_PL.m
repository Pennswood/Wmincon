function [mesh] = Precompute_PL(trimesh)
% Precompute_PL -- Precompute data needed for the computation of W, M and 
%                  HE of PL surfaces
%
%  Usage 
%    cmesh = Precompute_PL(trimesh,[ismatlab])
%  Inputs 
%    trimesh      cell of length 3,
%                 trimesh{1}: vertex list, Vx3 array, V = #vertices
%                 trimesh{2}: face list, Fx3 array, F = # faces
%
%  Outputs
%    pmesh        Preconditioned mesh
% 

mesh = trimesh;
mesh{3} = FindNeighbors(trimesh{2},size(trimesh{1},1));
mesh{4} = GetEdgeLists(trimesh{2},size(trimesh{1},1));

% 
% Copyright (c) 2017. Patrick Brogan and Thomas P.Y. Yu
% 