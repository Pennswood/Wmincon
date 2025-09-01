function t = MakeQuadCube()
% MakeQuadCube -- make the quadrilaterial mesh of a cube
%  Usage
%    mesh = MakeQuadCube
%  Inputs    nil
% 
%  Outputs
%    mesh    mesh{1}: order 0 jet (i.e. vertex position) list, 8x3x1
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

t{1}(1,:,1)=[-1;-1;-1];
t{1}(2,:,1)=[-1;-1; 1];
t{1}(3,:,1)=[-1; 1; 1];
t{1}(4,:,1)=[-1; 1;-1];
t{1}(5,:,1)=[ 1;-1;-1];
t{1}(6,:,1)=[ 1;-1; 1];
t{1}(7,:,1)=[ 1; 1; 1];
t{1}(8,:,1)=[ 1; 1;-1];

t{2}(1,:)=[1 2 3 4]; % left
t{2}(2,:)=[5 8 7 6]; % right
t{2}(3,:)=[1 5 6 2]; % bottom
t{2}(4,:)=[2 6 7 3]; % front
t{2}(5,:)=[3 7 8 4]; % top
t{2}(6,:)=[4 8 5 1]; % back

t{3}{1}=[4 5 2];
t{3}{2}=[1 6 3];
t{3}{3}=[2 7 4];
t{3}{4}=[3 8 1];
t{3}{5}=[8 1 6];
t{3}{6}=[5 2 7];
t{3}{7}=[6 3 8];
t{3}{8}=[7 4 5];

% 
% Copyright (c) 2005. Kyle McDonald
% 