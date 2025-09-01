function mesh = MakeDoubleSphereDg1h(g)
% Make a genus g double sphere with D_{g+1,j} symmetry

outer = MakeTriCarousel(g+1);
% move the first vertex to the end of the vertex list
outer{1} = [outer{1}(2:(g+3),:); outer{1}(1,:)];
outer{2} = mod(outer{2}-2,g+3)+1;
outer{3} = FindNeighbors(outer{2},length(outer{1}));

for i=1:2, outer = TriSubdivision(outer,'Loop'); end
outer{1} = 2*normr(outer{1});

NL = cell(1,g+1);
I = cell(1,g+1);
J = cell(1,g+1);
for i=1:(g+1)
    % find the adjacent vertices (neighbor list) of vertices 1,...,(g+1)
    NL{i} = outer{3}{i}-(g+1);
    % find indices of faces which have vertices 1,...,(g+1)
    [I{i},J{i}] = find(outer{2}==i);
end

% remove all faces with vertices 1,...,(g+1)
II=[];
for i=1:(g+1), II=[II I{i}']; end
outer{2}(II,:) = [];
outer{2} = outer{2} - (g+1);
outer{1}(1:(g+1),:) = [];

mesh = ConnectDoubleSpheres(outer,NL);
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));


            
    

