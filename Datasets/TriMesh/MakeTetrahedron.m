function Mesh = MakeTetrahedron(level)
% generate trianglar mesh for tetrahedron
% Mesh{1} - Vertex List; Mesh{2} - Face List;

if nargin==0, level=0; end

% Mesh{1} = [ sqrt(3)/2, -1/2, 0; -sqrt(3)/2, -1/2, 0; 0 1 0; 0 0 sqrt(2) ];
Mesh{1} = [ sqrt(3)/2, -1/2, -sqrt(2)/4; -sqrt(3)/2, -1/2, -sqrt(2)/4; 0 1 -sqrt(2)/4; 0 0 sqrt(2)*3/4 ];
Mesh{2} = [1 2 3; 2 1 4; 3 2 4; 1 3 4];

nv=size(Mesh{1},1);
Mesh{3}=FindNeighbors(Mesh{2},nv); 

for i=1:level
    Mesh=TriSubdivision(Mesh,'MidPoint');
end