function [E,dE] = HE_PL(cmesh)
% HE_PL -- Harmonic energy of a PL surface and its gradient w.r.t. vertex 
%          positions
%
%  Usage
%    [E,dE] = HE_PL(trimesh)
% 
%  Inputs
%    trimesh      cell of length 3,
%                 trimesh{1}: vertex list, Vx3 array, V = #vertices
%                 trimesh{2}: face list, Fx3 array, F = # faces
%                 trimesh{3}: neighbor list
%                 trimesh{4}: edge list
%
%  Outputs
%    E            harmonic energy of the input PL surface
%    dE           gradient of E
% 

V = cmesh{1};
EI = cmesh{4};
numVerts = length(V);
numEdges = length(EI{1});

if length(cmesh)<5
    sc = ones(numEdges,1)*(1/sqrt(3));
else
    sc = cmesh{5};
end

E = 0;
dE = zeros(numVerts,3);
for i = 1:numEdges
    v1 = EI{1}(i,1);
    v2 = EI{1}(i,2);
    V1 = V(v1,:);
    V2 = V(v2,:);
    edge = V1-V2;
    edgeLength = norm(edge);
    E = E + sc(i)*edgeLength^2;
    dE(v1,:) = dE(v1,:)+2*sc(i)*[edge(1),edge(2),edge(3)];
    dE(v2,:) = dE(v2,:)-2*sc(i)*[edge(1),edge(2),edge(3)];
end
end

%
% Copyright (c) 2017 Yilin Yang
%