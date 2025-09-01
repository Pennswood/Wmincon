function sdata = SubdivideEdge_CatmullClark(e)
% SubdivideEdge_CatmullClark --Implements Catmull-Clark scheme for edges in Quadrilateral Meshes.
%  Usage
%    EdgeVertex=SubdivideEdge_CatmullClark(edge)
%  Inputs
%    edge        The edge to be subdivided
%  Outputs
%    sdata       Edge vertex
%
%                   Mask (interior edge):
%                   1/16 o-----o 1/16
%                        |     |
%                        |     |
%                   3/8  o--v--o 3/8
%                        |     |
%                        |     |
%                   1/16 o-----o 1/16
%
%                   Mask (boundary edge):
%                   1/2 o---v---o 1/2
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.5 (p. 70-71)
%               

global VL FL NL EL EFL 

nv=size(VL,1); nf=size(FL,1); ne=length(EL); se =sort(EL(e,:));
f1= EFL(se(1),se(2));   
f2= EFL(se(2),se(1)); %adjacent face indices
v1 = VL(se(1),:);    v2 = VL(se(2),:); %The euclidean coords of the edge vertices.

if f2~=0 %Interior edge.
    F1 = FL(f1,:);F2 = FL(f2,:);
    fv1= sum(VL(F1,:))/4; fv2= sum(VL(F2,:))/4;
    sdata=(v1+v2+fv1+fv2)*(1/4);
else %Boundary edge, see figure 3.17 of the discussed subdiv notes.
    sdata=(v1+v2)*(1/2);
end

% 
% Copyright (c) 2005. Matthew Ferrara
% 