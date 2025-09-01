function sdata = SubdivideEdge_Loop(e)
% SubdivideEdge_Loop --Implements the Loop scheme for edges in triangular meshes.
%  Usage
%    EdgeVertex=SubdivideEdge_CatmullClark(edge)
%  Inputs
%    edge        The edge to be subdivided
%  Outputs
%    sdata       Edge vertex
%
%                   Mask (interior edge):
%                          1/8 
%                           o
%                          / \   
%                         /   \  
%                    3/8 o--v--o 3/8
%                         \   /
%                          \ /  
%                           o         
%                          1/8                       
%
%                   Mask (boundary edge):
%                   1/2 o---v---o 1/2
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.3 (p. 65-68)
%   
global VL FL NL EL EFL

vw=EL(e,1);
ve=EL(e,2);

pw = VL(vw,:);
pe = VL(ve,:);
[vn,vs] = Corner(vw,ve);
pn = VL(vn,:);

if vs~=0, % Interior Edge
    ps = VL(vs,:); 
    sdata = (pw+pe)*(3/8) + (pn+ps)*(1/8);
else    %Boundary Edge
    sdata = (pw+pe)*(1/2);
end

% 
% Copyright (c) 2005. Matthew Ferrara and Kyle McDonald
% 