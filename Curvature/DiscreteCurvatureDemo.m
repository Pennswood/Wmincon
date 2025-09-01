%Computes the discrete mean and gaussian curvatures of a torus. 

% tic, mesh=MakeTriTorus(20,50,0); toc, % gives a regularly triangulated torus
tic, mesh=MakeTriTorus(40,80,1); toc, % gives a irregularly triangulated torus
% tic, mesh=MakeTriMobius(50,30,0); toc,
% tic, mesh=MakeTriRing(20,20); toc,
% mesh = MakeK6Plane(30,30);

% tic, mesh=getTriNeigh(mesh); toc
tic, mesh{3}=FindNeighbors(mesh{2},length(mesh{1})); toc,

tic, curvatures = ComputeDiscreteCurvatures(mesh); toc

figure;
RenderMesh(mesh,2,curvatures(:,1))
title('Discrete Mean Curvature')
colorbar;

figure;
RenderMesh(mesh,2,curvatures(:,2))
title('Discrete Gaussian Curvature')
colorbar;
