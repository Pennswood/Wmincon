% QuadSubdivisionDemo
close all;

Demo=2;
NumIter=4;
if Demo==1,
    % Demo 1: Catmull-Clark, Mobius Strip
    cmesh = MakeQuadMobius(18,4);
    cmesh{3}=FindNeighbors(cmesh{2},length(cmesh{1}));
    NameOfScheme = 'CatmullClark';
elseif Demo==2,
    % Demo 2: Catmull-Clark, Prop mesh
    cmesh = ReadQuadMesh('Prop');
    cmesh{3}=FindNeighbors(cmesh{2},length(cmesh{1}));
    NameOfScheme = 'CatmullClark';
end

figure, RenderMesh(cmesh,0); axis off

tic,
mesh = cmesh;
for i=1:NumIter,
    mesh = QuadSubdivision(mesh,NameOfScheme);
    figure, RenderMesh(mesh,1); axis off
end
toc