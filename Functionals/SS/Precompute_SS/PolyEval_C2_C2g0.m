function [P, PU, PV, PUU, PUV, PVV] = PolyEval_C2_C2g0(cmesh,face,U,V,mode)

if nargin < 5
    mode = 0;
end
load QC2g0; load EigVinv_C2g0;
[C0, type] = Get2RingData(cmesh,face);

count=1;
for j=0:7
    for k=7-j:-1:0
        CD_degree(count,:)=[j,7-j-k,k];
        count=count+1;
    end
end
if type == 0 %type 0
    %calculate the BB polynomials
    [B,BU,BV,BUU,BUV,BVV] = BernPoly(CD_degree,U,V);
    TwoR2L = Q;
elseif type == 1 %type I
    [B,BU,BV,BUU,BUV,BVV] = EigFun_TypeI_C2g0(U,V,mode);
    TwoR2L = EigVinv;
else %type II
    [B,BU,BV,BUU,BUV,BVV] = BasisFun_TypeII_C2g0(U,V,type-20);
    TwoR2L = eye(size(C0,1));
end

CD = TwoR2L*cmesh{1}(C0,:);
% calculate the polynomial patch
P=B*CD;
PU=BU*CD;
PV=BV*CD;
PUU=BUU*CD;
PUV=BUV*CD;
PVV=BVV*CD;
