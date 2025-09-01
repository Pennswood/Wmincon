function W = WillmoreAtOneLevel(cmesh, face, scheme, N, level)
% compute W at a given level 
load Tri2;
W = 0;
w1 = 31/240-1/1200*15^(1/2);
w2 = 31/240+1/1200*15^(1/2);

for i = [1 3 4]
    [U,V] = QuadratureRulePts (N,Tri2{i}/2^level);
    fn = length(U)/7;
    % compute the patch data
    if strcmp(scheme,'Loop')
        C0 = Get1RingData(cmesh, face); % one ring control data
        C1 = cmesh{1}(C0,:);
        [P, PU, PV, PUU, PUV, PVV] = PolyEvalLoop(C1,U,V);
    elseif strcmp(scheme,'C2g0')
        [P, PU, PV, PUU, PUV, PVV] = PolyEval_C2_C2g0(cmesh,face,U,V);
    else
        disp(['No ', scheme, ' is supported!']);
    end
    % compute W1
    E = dot(PU,PU,2);
    F = dot(PU,PV,2);
    G = dot(PV,PV,2);
    n = cross(PU,PV,2);
    AreaE = (sum(n.^2,2).^(1/2));
    e1 = dot(PUU,n,2);
    g1 = dot(PVV,n,2);
    f1 = dot(PUV,n,2);
    top = e1.*G-2*f1.*F+g1.*E;        % H = (e.*G-2*f.*F+g.*E)/2(E.*G-F.^2)
    bottom = 2*(E.*G-F.^2);           %   = (top/bottom)/|n|
    HAreaE = top./bottom;             % integrand of M
    H2AreaE = HAreaE.^2./AreaE;       % integrand of W
    W1 = (1-3*w1-3*w2)*sum(H2AreaE(1:fn)) + w1*sum(H2AreaE(fn+1:4*fn))...
        + w2*sum(H2AreaE(4*fn+1:7*fn));
    TriArea = 1/2*1/N^2*(1/(2^(level+1)))^2; % area of the tris at each level
    W1 = W1 * TriArea;
    W = W + W1;
end

