function cmesh = MakeTriRomanSurface(level)
% MakeTriRomanSurface -- make a triangulated Roman surface
%  Usage
%    mesh = MakeTriRomanSurface([level])
%  Inputs    
%    level       number of levels of subdivision, optional
%  Outputs
%    cmesh       cmesh{1}: vertex list
%                cmesh{2}: face list
%                cmesh{3}: neighbor list
%

if nargin==0, level=5; end

cmesh = MakeOctahedron;

for i = 1:level
    V = cmesh{1};
    L = sqrt(sum(V.^2,2));
    V = V./[L,L,L];
    cmesh{1} = V;
    cmesh = TriSubdivision(cmesh,'MidPoint');
end

V = cmesh{1};
F = cmesh{2};

[~,ia,ib] = intersect(V,-V,'rows');
% Create a Deleted Vertex List
DV = [];
for i = 1:length(ia)
    % Make sure we are not deleting both vertices
    if (~ismember(ia(i),DV))
        DV = [DV,ib(i)];
    end
end

% Delete redundant vertices 
V(DV,:) = [];
% Create map from old vertex list to new vertex list
% Used to update F list
M = zeros(1,length(V)+length(DV));
M(DV) = -DV;
M(M==0) = 1:length(V);
       
% Delete redundant faces and update face list
F = M(F);
% Deleting faces where every vertex is deleted
F(all(F<0,2),:) = [];
% Fixing faces that have some deleted vertex
% Replacing with its vertex pair
[~,Locb] = ismember(-F(F<0),ib);
F(F<0) = M(ia(Locb));
F = unique(sort(F,2),'rows');

cmesh{1} = [V(:,2).*V(:,3), V(:,3).*V(:,1), V(:,1).*V(:,2)];
cmesh{2} = F;
cmesh{3} = FindNeighbors(cmesh{2},size(cmesh{1},1));
end

% 
% Copyright (c) 2017 Patrick Brogan
% 
