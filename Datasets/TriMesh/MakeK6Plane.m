function Mesh = MakeK6Plane(m,n)
% MakeK6Plane -- Make a planar triangulation with all equilaterial triangles
%  Usage
%    Mesh = MakeK6Plane(m,n)
%  Input
%    m       number of vertices in the y direction
%    n       number of vertices in the x direction
%
%  Output
%    Mesh    a planar triangulation with all equilaterial triangles
%              Torus{1}: vertex list
%              Torus{2}: face list              
% 

grids = [reshape(repmat((0:n-1), m, 1), n*m, 1), repmat((0:m-1)', n, 1)];
grids = ([1 1/2; 0  sqrt(3)/2] * grids')';

Mesh{1} = [grids, zeros(m*n,1)]; 
Mesh{2} = [];
for i=1:m-1,
    ind1 = (i:m:m*(n-2)+i)'; 
    ind2 = (i+m:m:m*(n-1)+i)'; 
    ind3 = ind1+1; ind4 = ind2+1;
    Mesh{2} = [Mesh{2}; [ind1, ind2, ind3]; [ind2, ind4, ind3]];
end

% Remove the two valence 2 corners
Mesh{1}(1,:)=[];
Mesh{1}(size(Mesh{1},1),:)=[];
Mesh{2}(1,:)=[];
Mesh{2}(size(Mesh{2},1),:)=[];
Mesh{2}=Mesh{2}-1;

% 
% Copyright (c) 2004. Yonggang Xue and Thomas P.Y. Yu
% 