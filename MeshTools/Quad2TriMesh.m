function trimesh = Quad2TriMesh(quadmesh)
% Quad2TriMesh -- Convert a quadrilateral mesh into a triangle mesh
%  Usage
%    trimesh = Quad2TriMesh(quadmesh)
%  Input
%    quadmesh     cell of length 3,
%                  quadmesh{1}: vertex list, Vx3 array, V = #vertices
%                  quadmesh{2}: face list, Fx4 array, F = # faces
%                  quadmesh{3}: neighbor lists     
%  Output
%    trimesh      cell of length 3,
%                  trimesh{1}: same as quadmesh{1}
%                  trimesh{2}: new face list, (2F)x3 array
%                  trimesh{3}: new neighbor lists
% 
%  Description
%    Each face in the input quad. mesh is cut into two triangles, using
%    one of the two diagonals; the diagonal is chosen to be the one
%    connecting the pair of vertices with the larger sum of angles, thus
%    avoiding obtuse triangles in the resulted triangle mesh.
%    

% 
% Copyright (c) 2005. Matthew Ferrara and Thomas P.Y. Yu
% 