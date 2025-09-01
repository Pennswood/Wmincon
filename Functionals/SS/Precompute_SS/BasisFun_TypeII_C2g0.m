function [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = BasisFun_TypeII_C2g0(U,V,l)
% EigFun_TypeII -- Evaluate the basis functions for a type II triangle
% (the limit functions by putting a 1 at a vetex of the two ring control
% data and 0 elsewhere)
%  Usage
%    [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = EigFun_TypeII(U,V,l)
%  Inputs
%    U,V           the (U,V) coordinates in the reference triangle, bounded
%                  by (0,0),(1,0),(0,1), column of any size.
%    l             type II(middle): 1; type II(left):2; type II(right):3 
%  Outputs
%   Phi,                         the values and derivatives of
%   PhiU, PhiV,                        eigen polynomials
%   PhiUU, PhiUV, PhiVV
%

%initialization
load T2toT0_C2g0; load Tri2; load QC2g0;
Ref = [0 0; 1 0; 0 1]';
m = length(U);
n = size(T2toT0{l,1},2);
Phi = zeros(m,n);
PhiU = Phi;
PhiV = Phi;
PhiUU = Phi;
PhiUV = Phi;
PhiVV = Phi;

% find the subtriangles (U,V) belong to and their coordinates w.r.t. the
% subtriangles
[U, V, ind] = TypeIIConfig(U,V);

%degrees of the BB polynomials
count=1;
for i=0:7
    for k=7-i:-1:0
        CD_degree(count,:)=[i,7-i-k,k];
        count=count+1;
    end
end

%calculate the BB polynomials
[B,BU,BV,BUU,BUV,BVV] = BernPoly(CD_degree,U,V);

for k = 1:4
    M=AffineX(Tri2{k},Ref);
    M1=JetX(M,1);
    M2=JetX(M,2);
    B1 = B(ind{k},:);
    % calculate the partial derivatives w.r.t. the original coordinate
    % system
    BU1 = M1(1,1)*BU(ind{k},:)+M1(1,2)*BV(ind{k},:); BV1=M1(2,1)*BU(ind{k},:)+M1(2,2)*BV(ind{k},:);
    BUU1 = M2(1,1)*BUU(ind{k},:)+M2(1,2)*BUV(ind{k},:)+M2(1,3)*BVV(ind{k},:);
    BUV1 = M2(2,1)*BUU(ind{k},:)+M2(2,2)*BUV(ind{k},:)+M2(2,3)*BVV(ind{k},:);
    BVV1 = M2(3,1)*BUU(ind{k},:)+M2(3,2)*BUV(ind{k},:)+M2(3,3)*BVV(ind{k},:);
    %calculate the basis functions
    Phi(ind{k},:) = B1*(Q*T2toT0{l,k});
    PhiU(ind{k},:) = BU1*(Q*T2toT0{l,k});
    PhiV(ind{k},:) = BV1*(Q*T2toT0{l,k});
    PhiUU(ind{k},:) = BUU1*(Q*T2toT0{l,k});
    PhiUV(ind{k},:) = BUV1*(Q*T2toT0{l,k});
    PhiVV(ind{k},:) = BVV1*(Q*T2toT0{l,k});
end

