function [B, T,c] = Cartesian2Barycentric(C, Triangle)
% Convert cartesian to barycentric coordinates (this code works in any
% spatial dimension n
% Inputs:
%    C -- points in R^n, array of size n x (p=any number)
%    Triangle -- I should call it `Simplex' instead, an array of size nx(n+1)
% Outputs:
%    B -- the barycentric of the input points w.r.t. the reference
%         triangle, array of size (n+1)xp
%

%#codegen
n=size(Triangle,1);
M=inv([Triangle;ones(1,n+1)]);
if size(C,2)==0
    B=[]; T=[];c=[]; 
    return    
end
B=[Triangle;ones(1,n+1)]\[C; ones(1,size(C,2))];

T=M(:,1:n); c=M(:,n+1); % B = T*C+c

% 
% Copyright (c) 2011. Thomas Yu
% 