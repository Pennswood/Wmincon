clear all

cmesh = MakeIcosahedron;
% cmesh = MakeOctahedron;
% cmesh = MakeTetrahedron;
for i=1:2
    cmesh=TriSubdivision(cmesh,'MidPoint');
    % cmesh{1}=normr(cmesh{1});
end
cmesh{1} = cmesh{1} + .05*randn(size(cmesh{1}));
figure, RenderMesh(cmesh); drawnow

scheme = 'Centroid'; % try: 'EffAreaCur' 'NormalCur' 'Centroid' 'Voronoi' 'Bobenko'
lambda = []; % only 'Bobenko' does not need regularization
FIX = 'Area'; % try 'FirstFace7', 'Area';
[Vopt] = Wmincon_PL(cmesh,[],[],scheme,'fmincon',lambda,FIX);
cmesh{1} = Vopt;

figure, RenderMesh(cmesh); drawnow