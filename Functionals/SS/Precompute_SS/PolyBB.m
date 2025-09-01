function [P,PU,PV,PUU,PUV,PVV,B,BU,BV,BUU,BUV,BVV] = PolyBB(CD, U, V, Triangle)
% PolyBB – Evaluate a Bernstein-Bezeir polynomial patch on U V plane
%  Usage
%    [P,PU,PV,PUU,PUV,PVV] = PolyBB(CD, U, V, Triangle)
%    [P,PU,PV,PUU,PUV,PVV,Bern,BU,BV,BUU,BUV,BVV] = PolyBB(CD, U, V, Triangle)
%  Inputs
%   CD            control data of a BB-patch,
%                 CD{1} is a list of the set {(i,j,k): i+j+k=D},
%                 CD{2} is a list of the corresponding BB coefficients
%   U,V           the (U,V) coordinates in the reference triangle, row vectors
%   Triangle      Reference triangle, a 2x3 matrix, optional. Default=[[0;0],[1;0];[0;1]]
%  Outputs
%   P             value of the polynomial at the input parameter values
%   PU            U derivative of the polynomial at the input parameter values
%   PV            V derivative of the polynomial at the input parameter values
%   PUU           UU derivative of the polynomial at the input parameter values
%   PUV           UV derivative of the polynomial at the input parameter values
%   PVV           VV derivative of the polynomial at the input parameter values
%   B, BU,
%   BV, BUU,      Bernstein-Bezier bases for points in (U,V)
%   BUV, BVV
% 

if nargin < 4
    Triangle = [[0;0],[1;0],[0;1]];
end

[B,BU,BV,BUU,BUV,BVV] = BernPoly(CD{1},U, V, Triangle);

%Evaluate polynomials
P=B*CD{2};
PU=BU*CD{2};
PV=BV*CD{2};
PUV=BUV*CD{2};
PVV=BVV*CD{2};
PUU=BUU*CD{2};


%
% Copyright (c) 2012. Andrew Zigerelli and Jingmin Chen
%