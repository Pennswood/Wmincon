function mesh = MakeDoubleSphereD3()
%%D3, D4, and A4
outer{1} = [sqrt(3)/2, -1/2, 0; -sqrt(3)/2, -1/2, 0; 0 1 0; 0 0 sqrt(2);...
    0 0 -sqrt(2)];
outer{2} = [2 1 4; 3 2 4; 1 3 4; 2 3 5; 1 2 5; 3 1 5];
outer{3} = FindNeighbors(outer{2}, size(outer{1},1));
outer = TriSubdivision(outer,'MidPoint');
outer = TriSubdivision(outer,'MidPoint');
outer{1} = 2*normr(outer{1});

NL = cell(1,3);
I = cell(1,3);
J = cell(1,3);
for i=1:3
    % find the adjacent vertices (neighbor list) of 1, 2 and 3
    NL{i} = outer{3}{i}-3;
    % find indices of faces which have vertices 1, 2 or 3
    [I{i},J{i}] = find(outer{2}==i);
end

% remove all faces with vertex 1, 2 or 3
outer{2}([I{1}' I{2}' I{3}'],:) = [];
outer{2} = outer{2} -3;
outer{1}([1 2 3],:) = [];

mesh = ConnectDoubleSpheres(outer,NL);
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));
