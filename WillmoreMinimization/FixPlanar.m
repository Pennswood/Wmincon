function [V,VarInds,FixInds]=FixPlanar(V)
% set the z-coordinates of all vertices to zero
V(:,3)=0;
FixInds = ((2*size(V,1)+1):(3*size(V,1)))';
VarInds = setdiff((1:length(V(:)))',FixInds);

end
%
% Copyright (c) 2017 Thomas Yu
%