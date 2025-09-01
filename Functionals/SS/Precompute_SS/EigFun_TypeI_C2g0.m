function [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = EigFun_TypeI_C2g0(U,V,mode)
% EigFun_TypeI -- Evaluate the basis functions for a type II triangle
%  Usage
%    [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = EigFun_TypeI(U,V,mode)
%  Inputs
%    U,V           the (U,V) coordinates in the reference triangle, bounded
%                  by (0,0),(1,0),(0,1), column of any size.
%    mode          0: the first eigen function is 1;
%                  1: the first eigen function is 0 (for display purpose).
%  Outputs
%   Phi,                         the values and derivatives of
%   PhiU, PhiV,                        eigen polynomials
%   PhiUU, PhiUV, PhiVV
%

if nargin < 4
    mode = 0;
end
%initialize
Phi = zeros(length(U),18);
PhiU = Phi;
PhiV = Phi;
PhiUU = Phi;
PhiUV = Phi;
PhiVV = Phi;
load QC2g0; load EigV_C2g0; load J_C2g0; load T1toT2_C2g0; load Tri2;
Ref = [0 0; 1 0; 0 1]';
Lambda = diag(J)';

[U1,V1,n,ind] = TypeIConfigLoop(U,V);

for i = [1 3 4]
    if (~isempty(ind{i}))
        CD_OneR = T1toT2{i}*EigV;        
        % find the linear map between the reference triangle and the i-th subtriangle
        [A, b]=AffineX(Tri2{i},Ref);
        % find the scaling relationship of the first and second order derivatives
        M1=JetX(A,1);
        M2=JetX(A,2);
        
        %calculate the basis functions B(U2, for the i-th subtriangle(type 2)
        if i == 1   
            l = 1;
        elseif i==3
            l = 2;
        else
            l = 3;
        end
        
        % [U2, V2]' = 2^n * A * [U, V]' + b = A *[U1,V1]' + b
        UV = A*[U1(ind{i})';V1(ind{i})'] + repmat(b,1,length(ind{i}));
        U2 = UV(1,:)';
        V2 = UV(2,:)';
        [Bi, BUi, BVi, BUUi, BUVi, BVVi] = BasisFun_TypeII_C2g0(U2,V2,l);
        
        %calculate the polynomials on the i-th subtriangle
        Phi1 = Bi*CD_OneR;
        PhiU1 = BUi*CD_OneR;
        PhiV1 = BVi*CD_OneR;
        PhiUU1 = BUUi*CD_OneR;
        PhiUV1 = BUVi*CD_OneR;
        PhiVV1 = BVVi*CD_OneR;
        
        
        %% use the chain rule to scale the derivatives
        % phi(U,V) = lambda^n * phi(U1,V1), where [U2, V2]' = 2^n * A * [U, V]' + b
        Phi(ind{i},:) = Phi1;
        % [Phi_U, Phi_V]' = lambda^n * 2^n * M1 * [Phi_U1, Phil_V1]'
        PhiU(ind{i},:)= bsxfun(@times,2.^n(ind{i}), ( M1(1,1)*PhiU1+M1(1,2)*PhiV1 ));
        PhiV(ind{i},:)= bsxfun(@times,2.^n(ind{i}), ( M1(2,1)*PhiU1+M1(2,2)*PhiV1 ));
        % [Phi_UU, Phi_UV, Phi_VV]' = lambda^n * 4^n * M2 * [Phi_UU1, Phi_UV1, Phil_VV1]'
        PhiUU(ind{i},:)= bsxfun(@times,4.^n(ind{i}), ( M2(1,1)*PhiUU1+M2(1,2)*PhiUV1+M2(1,3)*PhiVV1 ));
        PhiUV(ind{i},:)= bsxfun(@times,4.^n(ind{i}), ( M2(2,1)*PhiUU1+M2(2,2)*PhiUV1+M2(2,3)*PhiVV1 ));
        PhiVV(ind{i},:)= bsxfun(@times,4.^n(ind{i}), ( M2(3,1)*PhiUU1+M2(3,2)*PhiUV1+M2(3,3)*PhiVV1 ));
    end
end
EV = [1:15 17 18]; % eigen-vectors

% generalized eigenvectors
for gEV = 16
    Phi(:,gEV) = n.* Lambda(gEV-1).^(n-1 + (n-1<0)) .* Phi(:,gEV-1) + Lambda(gEV).^n .* Phi(:,gEV);
    PhiU(:,gEV) = n.* (Lambda(gEV-1)).^(n-1 + (n-1<0)) .* PhiU(:,gEV-1) + (Lambda(gEV)).^n .* PhiU(:,gEV);
    PhiV(:,gEV) = n.* (Lambda(gEV-1)).^(n-1 + (n-1<0)) .* PhiV(:,gEV-1) + (Lambda(gEV)).^n .* PhiV(:,gEV);
    PhiUU(:,gEV) = n.* (Lambda(gEV-1)).^(n-1 + (n-1<0)) .* PhiUU(:,gEV-1) + (Lambda(gEV)).^n .* PhiUU(:,gEV);
    PhiUV(:,gEV) = n.* (Lambda(gEV-1)).^(n-1 + (n-1<0)) .* PhiUV(:,gEV-1) + (Lambda(gEV)).^n .* PhiUV(:,gEV);
    PhiVV(:,gEV) = n.* (Lambda(gEV-1)).^(n-1 + (n-1<0)) .* PhiVV(:,gEV-1) + (Lambda(gEV)).^n .* PhiVV(:,gEV);
end

% eigen-vectors
Phi(:,EV) = bsxfun(@power,Lambda(EV),n) .* Phi(:,EV);
% [Phi_U, Phi_V]' = lambda^n * 2^n * M1 * [Phi_U1, Phil_V1]'
PhiU(:,EV) = bsxfun(@power,Lambda(EV),n) .* PhiU(:,EV);
PhiV(:,EV) = bsxfun(@power,Lambda(EV),n) .* PhiV(:,EV);
% [Phi_UU, Phi_UV, Phi_VV]' = lambda^n * 4^n * M2 * [Phi_UU1, Phi_UV1, Phil_VV1]'
PhiUU(:,EV) =bsxfun(@power,Lambda(EV),n) .* PhiUU(:,EV);
PhiUV(:,EV) =bsxfun(@power,Lambda(EV),n) .* PhiUV(:,EV);
PhiVV(:,EV) =bsxfun(@power,Lambda(EV),n) .* PhiVV(:,EV);

if mode
    Phi(:,1) = zeros(length(U),1);
else
    Phi(:,1) = ones(length(U),1);
end
PhiU(:,1) = zeros(length(U),1);
PhiV(:,1) = PhiU(:,1);
PhiUU(:,1) = PhiU(:,1);
PhiUV(:,1) = PhiU(:,1);
PhiVV(:,1) = PhiU(:,1);

indInf = find(n==inf); % find the extraordinary vertex
if ~isempty(indInf)
    Phi(indInf, 1) = ones(length(indInf),1);
    Phi(indInf, 2:end) = zeros(length(indInf),1);
end
