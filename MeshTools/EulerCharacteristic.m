function [chi,nv,ne,nf] = EulerCharacteristic(mesh)
% EulerCharacteristic -- Find the Euler characteristics of a mesh 
%  Usage
%    [chi,V,E,F] = EulerCharacteristic(mesh)
%  Inputs
%    mesh      input mesh, mesh{1} - vertex list, mesh{2} - face list
%  Outputs
%    chi       Euler characteristics V-E+F
%    V,E,F     number of vertices, edges and faces
% 

nv = size(mesh{1},1);
nf = size(mesh{2},1);
EI = GetEdgeLists(mesh{2},nv);
ne = size(EI{1},1);
chi = nv-ne+nf;
