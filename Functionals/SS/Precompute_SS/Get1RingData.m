function c = Get1RingData(mesh,face)
% Get1RingData -- Get the 1 ring control data for a triangle, starting from
%                 the three vertices of the triangle, which is different
%                 from the order in Sara's thesis
%  Usage
%    c = Get1RingData(mesh,face)
%  Inputs
%    mesh        the triangular mesh
%    face        the index of the triangle
%  Outputs
%    c           indices of the 1 ring data
% 

% add the three vertices of the triangle to c
c = mesh{2}(face,:);

% valence of three vertices
vl=[length(mesh{3}{c(1)}) length(mesh{3}{c(2)}) length(mesh{3}{c(3)})];
 
list = ReorientList(mesh{3}{c(1)},c(2),c(3));
% add the neighbors of the first vertex
c = [c list(3:vl(1))];
list = ReorientList(mesh{3}{c(2)},c(3),c(1));
% add the neighbors of the second vertex
c = [c list(4:vl(2))];
% add the neighbors of the third vertex
list = ReorientList(mesh{3}{c(3)},c(1),c(2));
c = [c list(4:vl(3)-1)];
c = int32(c);

%% this is the order in Sara's thesis 
% if sum(vl==[6 6 6])==3
%     c=c([6 7 8 5 1 2 9 4 3 10 12 11]);
% end

% 
% Copyright (c) 2012. Jingmin Chen
% 