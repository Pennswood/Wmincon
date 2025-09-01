function [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = EigFun(U,V, valence, mode)
%  EigFun -–  Compute the eigen functions and their derivatives
%             corresponding to a given valence(the first vertex in a
%             triangle has this valence)
%  Usage
%    [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = EigFun(U,V, valence, mode)
%  Inputs
%    U,V        the (U,V) coordinates in the reference triangle, row vectors
%    valence    the valence of the extraordinary (first) vertex
%    mode          0: the first eigen function is 1;
%                  1: the first eigen function is 0 (for display purpose).
%  Outputs
%   Phi,                         the values and derivatives of
%   PhiU, PhiV,                       the eigen functions
%   PhiUU, PhiUV, PhiVV
%
%  Comments
%   Uses Stam's algorithm
%

load Tri2;
load QLoop;
if nargin < 4
    mode = 0;
end
Ref = [[0;0],[1;0],[0;1]]; % reference triangle(domain)

% get the subdivision map and its eigenvalues and eigencevtors
Map = LoopSubdivideMap([valence,6,6]);
[Lambda, EigV] = getEig(valence);
Lambda = diag(Lambda)';
% map (U,V) points to level 0
[U1, V1, n, ind] = TypeIConfigLoop(U,V);

% initialization
nEig = size(EigV,2); % # of the eigenvalues(size of the subdivision matrix) 
Phi = zeros(length(U), nEig);
PhiU = zeros(length(U), nEig);
PhiV = zeros(length(U), nEig);
PhiUU = zeros(length(U), nEig);
PhiUV = zeros(length(U), nEig);
PhiVV = zeros(length(U), nEig);

% the exponents of the bernstein polynomial basis
CDBern{1} = BaryIndices(4);

% calculate eigen-functions and their derivatives
for i = [1 3 4]
    if ~isempty(ind{i})
        % BB control data for the i-th subtriangle
        CDBern{2} = Q*Map{i}*EigV;
        
        % find the linear map between the reference triangle and the i-th subtriangle
        [A, b]=AffineX(Tri2{i},Ref);
        % find the scaling relationship of the first and second order derivatives
        M1=JetX(A,1);
        M2=JetX(A,2);
        
        % [U2 V2] = 2^n * [U V] * A' + b = [U1,V1] * A' + b'
        UV = [U1(ind{i},:) V1(ind{i},:) ones(length(ind{i}),1)] *[A b]';
        U2 = UV(:,1);
        V2 = UV(:,2);
        
        [Phi1,PhiU1,PhiV1,PhiUU1,PhiUV1,PhiVV1] = PolyBB(CDBern,U2,V2);        
               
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

if valence == 3
    EV = 1:(nEig-1); % eigen-vectors
    gEV = nEig;     % generalized eigen-vectors
else
    EV = 1:nEig;
end

if valence == 3
    % generalized eigenvectors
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

% 
% Copyright (c) 2013. Jingmin Chen
%