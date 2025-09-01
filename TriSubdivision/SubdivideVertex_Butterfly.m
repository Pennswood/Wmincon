function sdata = SubdivideVertex_Butterfly(v)

global VL FL NL EL EFL

% The Butterfly scheme is interpolatory
sdata = VL(v,:,:);

% 
% Copyright (c) 2005. Thomas Yu
% 