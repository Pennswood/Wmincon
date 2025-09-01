function FL = Get1RingFaceList(vl)
% Get1RingFaceList -- Triangulate the 1 ring control data to form the face
%                     list
%  Usage
%    FL = Get1RingFaceList(vl)
%  Inputs
%    vl          valence of the three verteces
%  Outputs
%    FL          face list
% 

FL= [];
% connect neighbors of the first vertex
for i=2:vl(1)
    FL=[FL;[1 i i+1]];
end
FL=[FL; [1 vl(1)+1 2]];

% connect neighbors of the second vertex
for i=1:vl(2)-3
    FL=[FL;[2 vl(1)+i vl(1)+i+1]];
end
FL=[FL;[2 vl(1)+vl(2)-2 3]];

% connect neighbors of the third vertex
for i=1:vl(3)-4
    FL=[FL; [3 vl(1)+vl(2)-3+i vl(1)+vl(2)-3+i+1]];
end
FL=[FL; [3 vl(1)+vl(2)+vl(3)-6 4]];

% 
% Copyright (c) 2012. Jingmin Chen
%