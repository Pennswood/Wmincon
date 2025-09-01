% Number of Subdivision Steps
NumLevels = 5;
% Initial Data, (Kronecker Delta)
v{1} = [0,0];
v{2} = [1]; %Hermite Data

% Subdivision Mask
 HermiteScheme = {'Hermite2ID6','Hermite2ID4','HermiteQuincunxD4','HermiteSqrt3D6','HermiteButterfly','DualHermite2ID4'};
 ScalarScheme = {'BSpline','Scalar2ID6','Scalar2ID4','ScalarSqrt3D6', 'ScalarQuincunxD4', 'Butterfly','3DirBoxSpline','4DirBoxSplineDouble','ZwartPowell'};

% [A, M] = MakeMask2D(HermiteScheme{2}, -1/32); % Choose the scheme
% [A, M] = MakeMask2D(ScalarScheme{5}, -1/64); % Choose the scheme
% [A, M] = MakeMask2D('Hermite2ID4', -1/32); 
[A, M] = MakeMask2D('3DirBoxSpline');

% Perform subdivision
Fine_v = Subdivide(A, M, v, NumLevels);

% Visualize the result
[XGrid,YGrid,Zvalue]=SubdivisionPlot(Fine_v, M, NumLevels);