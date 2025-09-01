function mesh = ReadQuadMesh(Name)
% ReadQuadMesh -- Read a Quadrilateral Mesh
%  Usage
%    mesh = ReadQuadMesh(Name)
%  Inputs
%    Name    (e.g.: 'Cow', 'Bunny'...)
%  Outputs
%    mesh    mesh{1}: vertex list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

eval(['mesh=' Name ';']);

disp('Loaded file, finding neighbors...');
mesh{3}=FindNeighbors(mesh{2},length(mesh{1}));
disp('Neighbors found.');

% 
% Copyright (c) 2005, Kyle McDonald
% 