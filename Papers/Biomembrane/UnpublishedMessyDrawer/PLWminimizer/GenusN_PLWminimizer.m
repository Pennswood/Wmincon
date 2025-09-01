clear all

g = 3;
cmesh=MakeTriNTorus(g,'Coarse'); % three versions available, using the default one here
numSub=0;
for i=1:numSub, cmesh=TriSubdivision(cmesh,'MidPoint'); end
% perturb the vertices a little bit to avoid the singularity in the Bobenko
% Willmore energy
cmesh{1} = cmesh{1} + .01*randn(size(cmesh{1}));

% [Vopt] = Wmincon_PL(cmesh,[],[],'Bobenko','granso',[],'Area');
% cmesh{1} = Vopt;
scheme = 'Bobenko'; % try: 'EffAreaCur' 'NormalCur' 'HKS' 'MDSB' 'Bobenko'
lambda = 0; % only 'Bobenko' doesn't need regularization
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,'granso',lambda,'Area');
cmesh{1} = Vopt;

figure, RenderMesh(cmesh);

% I tried g=2,3,4 and in each case got a sphere like PL surface with
% Bobenko W-energy ~4pi. This is pretty much what we proved in the genus 1 
% case, except that I have no idea how the holes degenerate in the higher
% genus cases.
