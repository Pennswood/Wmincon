clear all

scheme = 'Voronoi'; % try: 'Centroid' 'NormalCur' 'EffAreaCur' 'Voronoi' 'Bobenko'
solver = 'granso';

mn=[10 16];
R = sqrt(2);
cmesh = MakeTriTorus(mn(1),mn(2),1,R,true);
cmesh{1} = cmesh{1} + .05*randn(size(cmesh{1}));

FIX = 'Area'; % 'Area', 'FirstFace7', 'FirstFace6'
lambda = [];
v0 = []; % .72;
[Vopt,output] = Wmincon_PL(cmesh,v0,[],scheme,solver); %,lambda,FIX);
cmesh{1} = Vopt;
figure, RenderMesh(cmesh)