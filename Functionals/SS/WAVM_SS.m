function [W, A, Vol, M, dW, dA, dVol, dM] = WAVM_SS(mesh)
% WAVM -- Evalualte WAVM and their gradients for a mesh. This
%         version uses a non-uniform sampling.
%
%  Usage
%    cmesh = MakeTriTorus(10,10);
%    mesh = Precompute_SS(cmesh, 'Loop', 10^-7, 10^-7);
%    [W, A, Vol, M, dW, dA, dVol, dM] = WAVM_SS(mesh);
%  Inputs
%    mesh          mesh data and basis data
%    VFL           all the two rings of regular faces around each vertex
%  Outputs
%    W,A,Vol,M       WAVM and their gradients
%    dW,dA,dVol,dM
% 

%% initialization
nv = size(mesh{1});
A = 0;
Vol = 0;
M = 0;
W = 0;
dA = zeros(nv);
dVol = zeros(nv);
dM = zeros(nv);
dW = zeros(nv);

for i = 1:size(mesh,2)
    % get the precomputed data
    faceList = mesh{2,i};
    basisList = mesh{3,i};
    quadWeight = mesh{4,i};
    nbasis = size(basisList,2);
    B = basisList(:,1:(nbasis/6));
    BU = basisList(:,(nbasis/6+1):(nbasis/3));
    BV = basisList(:,(nbasis/3+1):(nbasis/2));
    BUU = basisList(:,(nbasis/2+1):(nbasis/3*2));
    BUV = basisList(:,(nbasis/3*2+1):(nbasis/6*5));
    BVV = basisList(:,(nbasis/6*5+1):(nbasis));
    
    % preprocess data
    nPts = size(B,1);
    nCD = size(B,2);
    B = reshape(B',1,nCD,nPts);
    BU = reshape(BU',1,nCD,nPts);
    BV = reshape(BV',1,nCD,nPts);
    BUU = reshape(BUU',1,nCD,nPts);
    BUV = reshape(BUV',1,nCD,nPts);
    BVV = reshape(BVV',1,nCD,nPts);
    
    for j = 1:size(faceList,2)
        % get the control data for one single face
        C0 = faceList(:,j);
        CD = mesh{1}(C0,:);
        
        [W1, A1, Vol1, M1, dW1, dA1, dVol1, dM1] = WAVM_integrand(CD,B,BU,BV,BUU,BUV,BVV);
        
        % multiplied by the quadrature weights
        W = W + quadWeight'*W1(:);
        A = A + quadWeight'*A1(:);
        Vol = Vol + quadWeight'*Vol1(:);
        M = M + quadWeight'*M1(:);
        
        dW1 = permute(dW1, [3,1,2]);
        dW1 = mtimesx(quadWeight,'t',dW1);
        dW1 = reshape(dW1, nCD, 3);
        dA1 = permute(dA1, [3,1,2]);
        dA1 = mtimesx(quadWeight,'t',dA1);
        dA1 = reshape(dA1, nCD, 3);
        dVol1 = permute(dVol1, [3,1,2]);
        dVol1 = mtimesx(quadWeight,'t',dVol1);
        dVol1 = reshape(dVol1, nCD, 3);
        dM1 = permute(dM1, [3,1,2]);
        dM1 = mtimesx(quadWeight,'t',dM1);
        dM1 = reshape(dM1, nCD, 3);
        
        for k = 1:length(C0)
            dA(C0(k),:) = dA(C0(k),:) + dA1(k,:);
            dVol(C0(k),:) = dVol(C0(k),:) + dVol1(k,:);
            dM(C0(k),:) = dM(C0(k),:) + dM1(k,:);
            dW(C0(k),:) = dW(C0(k),:) + dW1(k,:);
        end
    end
end

M = -M;
dM = -dM;

%%
% Copyright (c) 2014. Jingmin Chen
%%