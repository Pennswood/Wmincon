function Mesh = MakeOctahedron(level)

Mesh{1} = [1 0 0; 0 1 0; -1 0 0; 0 -1 0; 0 0 1; 0 0 -1];
Mesh{2} = [1 2 5; 5 2 3; 5 3 4; 5 4 1; 1 4 6; 4 3 6; 3 2 6; 2 1 6];

nv = size(Mesh{1},1);
Mesh{3} = FindNeighbors(Mesh{2}, nv);

if nargin==0, level=0; end

for i=1:level
    Mesh=TriSubdivision(Mesh,'MidPoint');
end