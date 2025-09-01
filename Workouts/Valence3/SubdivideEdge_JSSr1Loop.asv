function sjet = SubdivideEdge_JSSr1Loop(e)

global VL FL NL EL EFL

% Note: these matrix masks are meant to hit from the right to 1x3 row
% vectors of order 1 jet data
r = 1;

% Edge Mask
t = [-0.0043, 0.0191, 0.0603]; % parameters of regular scheme
D0 = [2*t(3)+9/32 -8*t(3) -4*t(3); ...
    t(3) -10*t(3)/3+3/16 -2*t(3)/3; ...
    0 0 -2*t(3)+3/16];
D1 = D0 * S(inv([omega(3,6) omega(4,6)])*[omega(0,6) omega(1,6)],r);
D2 = [-2*t(3)+7/32 0 4*t(3); ...
    -t(3)/3+1/32 2*t(3)/3-1/16 4*t(3)/3-1/16; ...
    -t(3)/3+1/32 -2*t(3)/3+1/16 2*t(3)/3];
D3 = D2 * S(inv([omega(3,6) omega(4,6)])*[omega(0,6) omega(1,6)],r);

Flip = [0 1; 1 0];

v0=EL(e,1);
v1=EL(e,2); % v0<v1 in our convention
[v2,v3]=Corner(v0,v1); % the two vertices facing the edge e

jet0(:,:) = VL(v0,:,:);
jet1(:,:) = VL(v1,:,:);
jet2(:,:) = VL(v2,:,:);
jet3(:,:) = VL(v3,:,:);
NL0 = NL{v0}; k0 = length(NL0);
NL1 = NL{v1}; k1 = length(NL1);
NL2 = NL{v2}; k2 = length(NL2);
NL3 = NL{v3}; k3 = length(NL3);
% In case the two neighbor lists do not go in the same orientation...
[NL0,changed] = ReorderList(NL0, v1, v2);
if changed, jet0 = jet0*S(Flip); end
[NL1,changed] = ReorderList(NL1, v2, v0);
if changed, jet1 = jet1*S(Flip); end
[NL2,changed] = ReorderList(NL2, v0, v1);
if changed, jet2 = jet2*S(Flip); end
[NL3,changed] = ReorderList(NL3, v1, v0);
if changed, jet3 = jet3*S(Flip); end

%%%%
l0 = find(~(NL0-v1))-1; l1 = find(~(NL1-v0))-1;
l2 = find(~(NL2-v0))-1; l3 = find(~(NL3-v1))-1;
%%%% the actual application of the subdivision rule
sjet = RotateJet(jet0,l0,k0,r) * FakeOp(k0,r,6) * D0 + ...
    RotateJet(jet1,l1,k1,r) * FakeOp(k1,r,6) * D1 + ...
    RotateJet(jet2,l2,k2,r) * FakeOp(k2,r,6) * D2 + ...
    RotateJet(jet3,l3,k3,r) * FakeOp(k3,r,6) * D3 ;

% 
% Copyright (c) 2005. Thomas P.Y. Yu
%