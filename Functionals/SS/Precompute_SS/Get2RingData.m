function [c,type]=Get2RingData(mesh,face)
% Get2RingData -- Get the two rings of control data around a face in the
% control mesh
%    cmesh = MakeTriTorus(5,5);
%    [c,type]=Get2RingData(cmesh,1);
%  Inputs
%    mesh          control mesh
%    face          index of the face in the mesh to be evaluated
%  Outputs
%    c             the two rings of control data around a face
%    type          the type of a triangle, possible values:
%                  0: type 0; 
%                  1: type I; 
%                  21: type II(left);
%                  22: type II(middle); 
%                  23: type II(right).

%% Find the type of the triangle
type=0;
c=zeros(1,3);
c(1)=mesh{2}(face,1);
c(2)=mesh{2}(face,2);
c(3)=mesh{2}(face,3);
for i=1:3
    if length(mesh{3}{c(i)})~=6
        type=1;
        extr_v=i;
    end
end

%% Create the Ring around the triangle
if type==0
    %NL of the frist vertex modified
    list = ReorientList(mesh{3}{c(1)},c(2),c(3));
    c=[c list(3:6)];
    list = ReorientList(mesh{3}{c(2)},c(3),c(1));
    c=[c list(4:6)];
    list = ReorientList(mesh{3}{c(3)},c(1),c(2));
    c=[c list(4:5)];
    for i=4:length(c)
        if length(mesh{3}{c(i)})~=6
            type=2;
            extr_v=i;
        end
    end
end

%% Create the second ring for the type 0 triangle
if type==0
    list = ReorientList(mesh{3}{c(5)},c(1),c(4));
    c=[c list(3:5)];
    list = ReorientList(mesh{3}{c(6)},c(1),c(5));
    c=[c list(4:5)];
    list = ReorientList(mesh{3}{c(8)},c(2),c(7));
    c=[c list(3:5)];
    list = ReorientList(mesh{3}{c(9)},c(2),c(8));
    c=[c list(4:5)];
    list = ReorientList(mesh{3}{c(11)},c(3),c(10));
    c=[c list(3:5)];
    list = ReorientList(mesh{3}{c(12)},c(3),c(11));
    c=[c list(4:5)];
    
    c=c([16,15,14,17,6,5,13,18,7,1,4,27,19,8,2,3,12,26,20,9,10,11,25,21,22,23,24]);
end

%% Create the data for the type 1 triangle
if type==1
    %c=circshift(c',-(extr_v-1))';
    if extr_v~=1
        error('By convention, the extraoridinary vertex should be the first vertex in a face!');
    end
    list=ReorientList(mesh{3}{c(1)},c(2),c(3));
    c=[c list(3)];
    list=ReorientList(mesh{3}{c(2)},c(1),c(4));
    c=[c list(4:5)];
    list=ReorientList(mesh{3}{c(3)},c(1),c(2));
    c=[c list(4:5)];
    list=ReorientList(mesh{3}{c(4)},c(1),c(3));
    c=[c list(4:5)];
    list=ReorientList(mesh{3}{c(5)},c(2),c(10));
    c=[c list(4:5)];
    list=ReorientList(mesh{3}{c(7)},c(3),c(6));
    c=[c list(3:4)];
    list=ReorientList(mesh{3}{c(8)},c(3),c(7));
    c=[c list(3:4)];
    list=ReorientList(mesh{3}{c(10)},c(4),c(9));
    c=[c list(3:4)];
end

%% Create the data for the type 2 triangle
if type==2
    % adjacent_vetex denotes the vertices that are adjacent to the extr_vertex
    % j denotes the length of adjacent_vetex, which detemine whether the type 2 triangle is at the middle or not
    adjacent_v=[];
    for j=1:3   % check if c(1), c(2) and c(3) are adjacent to the extr_v
        list = mesh{3}{c(j)};
        for i=1:6
            if length(mesh{3}{list(i)})~=6
                adjacent_v=[adjacent_v, j];
            end
        end
    end
    j=length(adjacent_v);
    
    if j==1
        d = c;
        list = ReorientList(mesh{3}{d(4)},d(1),d(3));
        d=[d list(4:5)];
        list = ReorientList(mesh{3}{d(5)},d(1),d(4));
        d=[d list(4:5)];
        list = ReorientList(mesh{3}{d(6)},d(1),d(5));
        d=[d list(4:5)];
        if adjacent_v == 3 %type II (left)
            type = 22;
            list = ReorientList(mesh{3}{d(8)},d(2),d(7));
            d=[d list(3:5)];
            list = ReorientList(mesh{3}{d(9)},d(2),d(8));
            d=[d list(4:5)];
            c=d;
        elseif adjacent_v == 2 %type II(right)
            type = 23;
            list = ReorientList(mesh{3}{d(8)},d(2),d(7));
            d=[d list(3:4)];
            list = ReorientList(mesh{3}{d(11)},d(3),d(10));
            d=[d list(4:5)];
            list = ReorientList(mesh{3}{d(12)},d(3),d(11));
            d=[d list(4)];
            c=d;
        end
    end
    
    if j==2 && isequal(adjacent_v,[1 3]) %type II(middle)
        type = 21;
        d = c(1:10);
        list = ReorientList(mesh{3}{d(3)},d(1),d(2));
        d=[d list(4)];
        list = ReorientList(mesh{3}{d(6)},d(1),d(5));
        d=[d list(3:5)];
        list = ReorientList(mesh{3}{d(8)},d(2),d(7));
        d=[d list(3:5)];
        list = ReorientList(mesh{3}{d(9)},d(2),d(8));
        d=[d list(4:5)];
        list = ReorientList(mesh{3}{d(11)},d(3),d(10));
        d=[d list(3:4)];
        c=d;
    end
end


% 
% Copyright (c) 2012. Jingmin Chen
%               
% 