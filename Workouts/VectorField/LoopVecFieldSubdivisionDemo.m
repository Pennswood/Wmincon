function mesh=LoopVecFieldSubdivisionDemo()



m = input('> Please specify the sampling size of torus m and n:\n    m=');
n = input('    n=');
if m<3 | n<3, error('m and n should be numbers >= 3'); end,
cmesh = MakeTriTorus(m,n);


% Build adjacency lists
nv=size(cmesh{1},1);
cmesh{3}=FindNeighbors(cmesh{2},nv);
cmesh{4}=rand(nv,2);

NumSubdivision=input('> choose the number of subdivision steps: ');


mesh = cmesh;
% figure, RenderMesh(mesh,0);
% hold on, axis(axis), DrawVecField(mesh);
for i=1:NumSubdivision,
    mesh=LoopVecFieldSubdivision(mesh);
%     figure, RenderMesh(mesh,0);
%     hold on, axis(axis), DrawVecField(mesh);
end
figure, RenderMesh(mesh,0);
hold on, axis(axis), DrawVecField(mesh);