function y = normr(x)
% normr -- normalize the rows of a matrix
%  Usage
%    y = norm(x)
%  Inputs
%    x      a matrix, typically the vertex list of a mesh
%  Outputs
%    y      row normalized version of x
% 

lens = sqrt(sum(x.^2, 2));
y=bsxfun(@rdivide,x,lens);