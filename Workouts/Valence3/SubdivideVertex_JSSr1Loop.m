function sjet = SubdivideVertex_JSSr1Loop(v)

% only for valence 6 and valence 3

global VL FL NL EL EFL

NLv=NL{v};
k=length(NLv); % valence of v, assumed to be either 6 or 3

Flip = [0 1; 1 0];

r=1;
% ordinary vertex mask
t = [-0.0043, 0.0191, 0.0603]; % parameters of regular scheme
H0 = diag([6*t(3)+11/32, 1/2-24*(t(1)+t(2)), 1/2-24*(t(1)+t(2))]);
H1 = [-t(3)+7/64 8*t(2) 4*t(2); ...
    -t(3)/3+1/32 4*t(1)+5*t(2)+t(3)/3-1/16 -1/16+8*t(1)+5*t(2)+t(3)/3; ...
    0 0 1/16-12*t(1)-5*t(2)-t(3)/3];
H2 = H1*S(inv([omega(1,6) omega(2,6)])*[omega(0,6) omega(1,6)],r);
H3 = H1*S(inv([omega(2,6) omega(3,6)])*[omega(0,6) omega(1,6)],r);
H4 = H1*S(inv([omega(3,6) omega(4,6)])*[omega(0,6) omega(1,6)],r);
H5 = H1*S(inv([omega(4,6) omega(5,6)])*[omega(0,6) omega(1,6)],r);
H6 = H1*S(inv([omega(5,6) omega(6,6)])*[omega(0,6) omega(1,6)],r);

% valence 3 vertex mask
s1=0.1828; s5 = 0.01054; s6=-0.05823; s3=-4*s5; s4=-3*s5/2;
s2 = (63-288*s1-1152*t(3)+6144*s1*t(3)+4096*t(3)^2)/(12288*t(3));
E0 = diag([1-k*s1,s6,s6]);
E1 = [s1 s3 s3*cos(2*pi/k); s2 s4 s5; 0 0 2*s4*cos(2*pi/k)-2*s5];
E2 = E1*S(inv([omega(1,k) omega(2,k)])*[omega(0,k) omega(1,k)],r);
E3 = E1*S(inv([omega(2,k) omega(3,k)])*[omega(0,k) omega(1,k)],r);

jet0(:,:) = VL(v,:,:);
for i=1:k
    jeti{i}(:,:) = VL(NLv(i),:,:);
    NLvi{i} = NL{NLv(i)};
    ki(i) = length(NLvi{i});
    lasti=i-1; if i==1, lasti = k; end
    [NLvi{i},changed] = ReorderList(NLvi{i}, v, NLv(lasti));
    if changed, jeti{i} = jeti{i}*S(Flip); end
    li(i) = find(~(NLvi{i}-v))-1;
    jeti{i} = RotateJet(jeti{i},li(i),ki(i),r);
end

if k==6,
    sjet = jet0*H0 + jeti{1}*H1 + jeti{2}*H2 + jeti{3}*H3 + ...
        jeti{4}*H4 + jeti{5}*H5 + jeti{6}*H6;
elseif k==3,
    sjet = jet0*E0 + jeti{1}*E1 + jeti{2}*E2 + jeti{3}*E3;
end

% 
% Copyright (c) 2005. Thomas P.Y. Yu
%