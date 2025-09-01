% Results vary a lot when the initial mesh involves a random perturbation.
% It is virtually impossible to reproduce the exact results in the paper,
% but in general the minimization process tends to `fold up' or degenerate 
% the triangles.
% 

% (a) genus 1 initial mesh
cmesh = MakeTriTorus(5,8);
cmesh{1} = cmesh{1} + .1*randn(size(cmesh{1}));
figure, RenderMesh(cmesh), drawnow

% % Failure of naive W_Voronoi minimization for solving the g=1 Willmore
% % problems.
% cmesh_Voronoi = cmesh;
% [Vopt] = Wmincon_PL(cmesh_Voronoi,[],[],'Voronoi','fmincon');
% cmesh_Voronoi{1} = Vopt;
% figure, RenderMesh(cmesh_Voronoi), drawnow

% (b) Failure of naive W_NormalCur minimization for solving the g=1 Willmore
% problems.
cmesh_NormalCur1 = cmesh;
[Vopt] = Wmincon_PL(cmesh_NormalCur1,[],[],'NormalCur','fmincon');
cmesh_NormalCur1{1} = Vopt;
figure, RenderMesh(cmesh_NormalCur1), drawnow

pause

% (c) genus 0 initial mesh
cmesh = MakeOctahedron;
for i=1:2, cmesh=TriSubdivision(cmesh,'MidPoint'); end
cmesh{1} = cmesh{1} + .05*randn(size(cmesh{1}));
figure, RenderMesh(cmesh), drawnow

% (d) Success of naive W_NormalCur minimization for solving the g=0 Willmore
% problems.
cmesh_NormalCur = cmesh;
[Vopt] = Wmincon_PL(cmesh_NormalCur,[],[],'NormalCur','snopt');
cmesh_NormalCur{1} = Vopt;
figure, RenderMesh(cmesh_NormalCur), drawnow

