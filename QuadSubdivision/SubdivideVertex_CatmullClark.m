function sdata = SubdivideVertex_CatmullClark(v)
% SubdivideVertex_CatmullClark --Implements Catmull-Clark scheme for quadrilateral mesh vertices.
%  Usage
%    EvenControlPoint = SubdivideVertex_CatmullClark(f)
%  Inputs
%    f           The index of the face whose control point is to be computed.
%  Outputs
%    sdata       Even Control Point
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.5 (p. 70-71)
%                Masks given in Part (b) of Figure 3.17 (p. 71).
%  

global VL FL NL EL EFL

neighbors=NL{v};
valence=length(neighbors);

V = VL(v,:);
Interior = (length(find([EFL(v,neighbors(1)), EFL(neighbors(1),v)]))>1)&...
    (length(find([EFL(v,neighbors(valence)), EFL(neighbors(valence),v)]))>1);
if Interior % Not a boundary vertex
    s1=sum(VL(neighbors,:));
    x1=EFL(neighbors,v)';
    x2=EFL(v,neighbors);
    faces = unique([x1, x2]);
    faces = faces(find(faces));   
    s2=sum(VL(FL(faces,:),:))/4;
    sdata=((valence-2)/valence)*V+(1/valence^2)*(s1+s2);
else % A boundary vertex
    n1=VL(neighbors(1),:);
    n2=VL(neighbors(valence),:);
    sdata=(3/4)*V+(1/8)*(n1+n2);
end

% 
% Copyright (c) 2005. Matthew Ferrara
% 