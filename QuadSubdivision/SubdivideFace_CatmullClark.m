function sdata = SubdivideFace_CatmullClark(f)
% SubdivideFace_CatmullClark --Implements Catmull-Clark scheme for faces in Quadrilateral Meshes.
%  Usage
%    FaceControlPoint = SubdivideFace_CatmullClark(f)
%  Inputs
%    f           The index of the face whose control point is to be computed.
%  Outputs
%    sdata       Face Control Point (Catmull-Clark scheme averages the face's vertices).
%
%                   Mask :
%                   1/4  o-----o 1/4
%                        |     |
%                        |  v  |
%                        |     |
%                   1/4  o-----o 1/4
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.5 (p. 70-71)
%  

global VL FL NL EL EFL

face = FL(f,:);
sdata = sum(VL(face,:))/4; % New face point is average of the face's vertices.

% 
% Copyright (c) 2005. Matthew Ferrara
% 