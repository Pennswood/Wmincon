function t = MakeQuadCarousel(k)
% MakeQuadCarousel -- make the quadrilaterial mesh of a `carousel'
%  Usage
%    mesh = MakeQuadCarousel(k)
%  Inputs    
%    k       valence of the `top' of the `carousel'
%  Outputs
%    mesh    mesh{1}: vertex position list, (k+2)x3
%            mesh{2}: face list, kx4
%            mesh{3}: neighbor list
%

% vertices
t{1}(1,:) = [0 0 1];
t{1}(k+2,:) = [0 0 -1];
for i=0:(k-1),
    t{1}(i+2,:)=[cos(i*2*pi/k) sin(i*2*pi/k) 0];
end

% faces
for i=1:(k-1),
    t{2}(i,:) = [1 i+1 k+2 i+2];
end
t{2}(k,:) = [1 k+1 k+2 2];

% neighbor list
t{3}=FindNeighbors(t{2},length(t{1}));

% 
% Copyright (c) 2005. Thomas P.-Y. Yu
% 