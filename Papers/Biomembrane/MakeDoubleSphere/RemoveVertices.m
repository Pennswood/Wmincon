function [trimmedmesh, NL] = RemoveVertices(mesh, vertices)

vertices = sort(vertices); % ...

K = length(vertices);

for v=1:K,
    NL{v} = mesh{3}{vertices(v)}; % neighbor lists in the original indices
    % need to fix the indices in NL{:}, taking into account that they
    % will be changed after we remove the vertices
    for i=1:(K-1),
        I = find( NL{v}>vertices(i) & NL{v}<vertices(i+1) );
        NL{v}(I) = NL{v}(I)-i;
    end
    I = find( NL{v}>vertices(K) );
    NL{v}(I) = NL{v}(I)-K;
end

trimmedmesh{1} = mesh{1}; trimmedmesh{2} = mesh{2}; 
for v=1:K,
    trimmedmesh = RemoveVertex(trimmedmesh, vertices(v));
    vertices((v+1):end) = vertices((v+1):end)-1;
end

function trimmedmesh = RemoveVertex(mesh, vertex)
V = mesh{1};
V(vertex,:)=[]; % remove the vertex
%
F = mesh{2};
R=find(F(:,1)==vertex);
for c=2:size(F,2),
    R = union(R,find(F(:,c)==vertex));
end
F(R,:)=[]; % remove all faces containing `vertex'
I=find(F>vertex); % all vertex indices larger than 'vertex' must be 
F(I)=F(I)-1;      % reduced by one
%
trimmedmesh{1}=V; trimmedmesh{2}=F;


