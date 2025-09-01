clear all

scheme='Loop';

cmesh=MakeTriNTorus(2,'LowValence');
% cmesh{1}(:,3) = cmesh{1}(:,3)/2;
for i=1:1, cmesh=TriSubdivision(cmesh,scheme); end

% Button surface with three orthogonal mirror symmetry planes
v0 = .66; 
% m0 = 1.084; 
% Lawson surface with threefold symmetry
% v0 = .67;
% m0 = 1.037;

% load Figure15/Genus2Lawson/cmesh(v0=0.62).mat
% for v0 = 0.63:.01:.90
    [Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-9,10^-9,'fmincon');
    cmesh{1} = Vopt;
%     eval(sprintf('save Figure15/Genus2Lawson/cmesh(v0=%0.2f).mat cmesh',v0));
% end

% solving the problem this way, we get stuck in a local minmizer with
% W~=22.675, the surface does not look like a button surface.
%
% Jingmin used the same mesh and was able to get a minimizer with
% W~=22.258.