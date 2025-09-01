function [c1,c2]=Corner(v1,v2)
% Corner -- Find the two vertices facing a given edge
%  Usage
%    [c1,c2]=Corner(v1,v2)
%  Inputs
%    v1,v2     indices of two connected vertices, 
%  Outputs
%    c1,c2     indices facing the edge, c1=0 or c2=0 if the edge is a boundary edge       
% 
%  Comments
%     Used by the various subdivision functions
%

global FL EFL

f1=EFL(v1,v2);
f2=EFL(v2,v1);

if f1~=0
    c1=setdiff(FL(f1,:),[v1,v2]);
else
    c1=0;
end
if f2~=0
    c2=setdiff(FL(f2,:),[v1,v2]);
else
    c2=0;
end

%%%%%%%%%%%%%%%%
%%% By Gang Xie, not sure why he did the following.
%%%%%%%%%%%%%%%%
% global NL;
% NLv1 = NL{v1};
% NLv2 = NL{v2};
% data = intersect(NLv1,NLv2);
% n = length(data);
% if n==1
%     c1 = data;
%     c2 = 0;
% elseif n==2
%     c1 = data(1);
%     c2 = data(2);
% else
%     ind = find(NLv1==v2);
%     NLv1 = [NLv1 NLv1];
%     c1 = NLv1(ind+1);
%     c2 = NLv1(ind-1+length(NL{v1}));
% end

% 
% Copyright (c) 2005. Thomas P.Y. Yu
%
% Modified by Gang Xie, June 2007
%
% Un-modified by Thomas Yu, May 2012
% 