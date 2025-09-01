clear all

load figure18f.mat % results from 2 steps of iterative refinement

[W,A,V,M,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh,'Loop',[],[])); W

scheme = 'Loop';
solver = 'fmincon';

% one more step of iterative refinement
cmesh=TriSubdivision(cmesh,scheme);
[Vopt] = Wmincon_SS(cmesh,[],[],scheme,10^-9,10^-9,solver);
cmesh{1} = Vopt;
figure, RenderMesh(cmesh,10);
cmesh_fine = cmesh;
for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
hold on, RenderMesh(cmesh_fine,1), drawnow
[W,A,V,M,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh,'Loop',[],[])); W