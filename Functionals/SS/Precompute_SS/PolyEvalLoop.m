function [P, PU, PV, PUU, PUV, PVV] = PolyEvalLoop(CD,U,V,mode)

if nargin < 4
    mode = 0;
end

valence = size(CD,1) - 6;
load QLoop;

if valence == 6
    CDBern{1} = BaryIndices(4);
    CDBern{2} = Q * CD;
    [P, PU, PV, PUU, PUV, PVV] = PolyBB(CDBern,U,V);
else
    [dummy, EigV, invEigV] = getEig(valence);
    %eigen-decomposition, calculate the coefficients of eigen-vectors
    alpha = invEigV * CD;    
    % calculate the eigen-functions
    [Phi, PhiU, PhiV, PhiUU, PhiUV, PhiVV] = EigFun(U,V, valence,mode);
    % calculate the polynomial patch
    P=Phi*alpha;
    PU=PhiU*alpha;
    PV=PhiV*alpha;
    PUU=PhiUU*alpha;
    PUV=PhiUV*alpha;
    PVV=PhiVV*alpha;   
end