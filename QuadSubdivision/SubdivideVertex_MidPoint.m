function sdata = SubdivideVertex_MidPoint(v)

global VL FL NL EL EFL

% The scheme is interpolatory
sdata = VL(v,:,:);

% 
% Copyright (c) 2005. Thomas Yu
% 