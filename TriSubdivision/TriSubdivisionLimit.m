function lmesh=TriSubdivisionLimit(cmesh,NameOfScheme)
% TriSubdivisionLimit -- Move the vertices to the subdivision limit positions
%  Usage
%    lmesh=TriSubdivisionLimit(cmesh,NameOfScheme)
%  Inputs
%    cmesh         coarsh mesh
%    NameOfScheme  name of the scheme
%  Outputs
%    lmesh         "limit mesh"
% 

global VL FL NL
%% vertex, face and neighbor lists
VL=cmesh{1}; FL=cmesh{2}; NL=cmesh{3};
nv=size(VL,1);

for i=2:length(cmesh),
    lmesh{i}=cmesh{i};
end
lVL = cmesh{1};

% limit vertices:
eval(['SubdivideLimit = @SubdivideLimit_' NameOfScheme ';']);
for v=1:nv,
    nvert = feval(SubdivideLimit,v);
    lVL(v,:,:)=nvert;
end
lmesh{1}=lVL;

% 
% Copyright (c) 2006. Thomas P.Y. Yu
%