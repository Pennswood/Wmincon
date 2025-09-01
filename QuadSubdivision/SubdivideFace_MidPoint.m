function sdata = SubdivideFace_MidPoint(f,varargin)
% SubdivideFace_MidPoint --Implements midpoint subdivision scheme for faces in Quadrilateral Meshes.
%  Usage
%    FaceControlPoint = SubdivideFace_MidPoint(f)
%  Inputs
%    f           The index of the face whose control point is to be computed.
%  Outputs
%    sdata       Face Control Point (MidPoint subdivision scheme averages the face's vertices).
%
%                   Mask :
%                   1/4  o-----o 1/4
%                        |     |
%                        |  v  |
%                        |     |
%                   1/4  o-----o 1/4
%  

global VL FL NL EL EFL

face = FL(f,:);
sdata = sum(VL(face,:))/4; % New face point is average of the face's vertices.

% 
% Copyright (c) 2005. Matthew Ferrara
% 