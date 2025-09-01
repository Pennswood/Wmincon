function [GridSize_all_levels, W_all_levels] = WillmoreAdaptive_accurate(cmesh, face, scheme, level, error)
% WillmoreAdaptive -- Generate the grid size and W at each level of an
% irregular face
%
%  Inputs
%    cmesh         coarse control mesh
%    face          index of a triangular face
%    scheme        'Loop', or 'Zero'
%    level         the highest level
%    error         the relative error of W
%  Outputs
%    Gridsizes_all_levels  grid size at each level
%    W_all_Levels          W at each level
%

% initialize
load Tri2
GridSize_all_levels = zeros(level+1,1);
W_all_levels = zeros(level+2,1);

% compute W and grid size for level 0
W0 = 0;
N = 1;
W1 = WillmoreAtOneLevel(cmesh, face, scheme, N, 0);
while (abs(W0-W1)/abs(W0))>error && N<10,
    W0 = W1;
    N = N+1;
    W1 = WillmoreAtOneLevel(cmesh, face, scheme, N, 0);
end
if N>1
    N = N-1;
else
    N = 1;
end
GridSize_all_levels(1) = N;
W_level = WillmoreAtOneLevel(cmesh, face, scheme, N, 0);
W_all_levels(1) = W_level;
W_all = W0;

%% calculate W for each level
if level>0
    for i = 1:level
        % find the sampling size for each level
        W0 = 0;
        N = 1;
        W1 = WillmoreAtOneLevel(cmesh, face, scheme, N, i);
        while (abs(W0-W1)/abs(W_all))>error && N<10,
            W0 = W1;
            N = N+1;
            W1 = WillmoreAtOneLevel(cmesh, face, scheme, N, i);
        end
        if N>1
            N = N-1;
        else
            N = 1;
        end
        W_all = W_all + W0;
        GridSize_all_levels(i+1) = N;
        W_level = WillmoreAtOneLevel(cmesh, face, scheme, N, i);
        W_all_levels(i+1) = W_level;
    end
end


%% willmore of Tri2{2}/2^level
[U,V] = QuadratureRulePts (N,Tri2{2}/2^level);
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
w1 = 31/240-1/1200*15^(1/2);
w2 = 31/240+1/1200*15^(1/2);
W1 = (1-3*w1-3*w2)*sum(H2AreaE(1:fn)) + w1*sum(H2AreaE(fn+1:4*fn))...
    + w2*sum(H2AreaE(4*fn+1:7*fn));
TriArea = 1/2*(1/(2^(level+1)))^2;
W0 = W1 * TriArea;

W_all_levels(end) = W0;
