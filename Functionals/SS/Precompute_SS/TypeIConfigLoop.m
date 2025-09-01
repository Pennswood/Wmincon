function [U, V, n, ind] = TypeIConfigLoop(U,V)
% TypeIConfigLoop -- Preprocess points (U,V) and get the information of
% their levels and indices
%  Usage
%    [U, V, n, ind] = TypeIConfigLoop(U,V)
%  Inputs
%    U,V           the (U,V) coordinates in the reference triangle, bounded
%                  by (0,0),(1,0),(0,1), column of any size.
%  Outputs
%    U,V           the scaled (U,V) coordinates, all lie at level 0
%    n             level of (U,V)
%    ind           index of the subtriangle (U,V) belongs to
%

Ref = [[0;0],[1;0],[0;1]];

% find levels of all points
uvw = Cartesian2Barycentric([U';V'],Ref);
v = uvw(2,:);
w = uvw(3,:);
n = floor(log2(1./(v+w)))'; 

% bring all the points back to level 0
U = 2.^n.*U; 
V = 2.^n.*V;   

uvw = Cartesian2Barycentric([U';V'],[[0;0],[1;0],[0;1]]);
u = uvw(1,:); 
v = uvw(2,:); 
w = uvw(3,:);

% find which subtriangle each point belong to
k = 1*(((u<= 1/2)+ (v<= 1/2) + (w<= 1/2)) == 3) + 2*(u>1/2) + 3*(v>1/2) + 4*(w>1/2); 
k = k(:);
for i = [1 3 4],
    ind{i} = find(k == i);
end

%
% Copyright (c) 2012. Jingmin Chen
%