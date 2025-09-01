function mesh = MakeDoubleSphereD4()
%%D3, D4, and A4
outer{1} = [-0.5 -0.5 0; 0.5 -0.5 0; 0.5 0.5 0; -0.5 0.5 0; 0 0 sqrt(2);...
    0 0 -sqrt(2)];
outer{2} = [1 2 5; 2 3 5; 3 4 5; 4 1 5; 2 1 6; 3 2 6; 4 3 6; 1 4 6];
outer{3} = FindNeighbors(outer{2}, size(outer{1},1));
outer = TriSubdivision(outer,'MidPoint');
outer = TriSubdivision(outer,'MidPoint');
outer{1} = 2*normr(outer{1});

NL = cell(1,4);
I = cell(1,4);
J = cell(1,4);
for i=1:4
    % find the adjacent vertices (neighbor list) of 1, 2 and 3
    NL{i} = outer{3}{i}-4;
    % find indices of faces which have vertices 1, 2 or 3
    [I{i},J{i}] = find(outer{2}==i);
end

% remove all faces with vertex 1, 2 or 3
outer{2}([I{1}' I{2}' I{3}' I{4}'],:) = [];
outer{2} = outer{2} - 4;
outer{1}([1 2 3 4],:) = [];

mesh = ConnectDoubleSpheres(outer,NL);
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));
