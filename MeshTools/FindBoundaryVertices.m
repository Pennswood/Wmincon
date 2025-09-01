function bvertices = FindBoundaryVertices(mesh)
% FindBoundaryVertices -- Find the boundary vertices in a mesh
%  Usage
%    bvertices = FindBoundaryVertices(mesh)
%  Input
%    mesh         cell of length 3,
%                  mesh{1}: vertex list
%                  mesh{2}: face list
%                  mesh{3}: neighbor lists, optional
%  Output
%    bvertices    indices of the boundary vertices, array of length b,
%                 b = number of boundary vertices; typically b = O(sqrt(#vertices))
%    

nv = size(mesh{1},1); % number of vertices
nf = size(mesh{2}); % number of faces
% we count how many faces are attached to each vertex;
% in a VRML data-structure, it simply is how many times the vertex
% shows up in the face list.
fcounts = zeros(1,nv); 
for f = 1:nf,
    fverts = mesh{2}(f,:);
    fcounts(fverts)=fcounts(fverts)+1;
end

% we find many vertices are adjacent to each vertex
if length(mesh)<3, % i.e. mesh{3} is not provided,
    [dontcare,valences]=FindNeighbors(mesh{2},nv);
else
    for v=1:nv, valences(v)=length(mesh{3}{v}); end
end

% a vertex is a boundary one iff the number of neighboring vertices is
% straightly larger than the number neighboring faces
bvertices = find(valences>fcounts);

% 
% Copyright (c) 2005. Thomas P.Y. Yu
% 