% Number of Subdivision Steps
NumLevels = 15;
% Initial Data, Kronecker Delta in this case
v{1} = [0]; v{2}=[1];
% v{1} = [-1; 0; 1; 2]; v{2} = [.5; 1; .8; .2];

% v{1} = (-10:10)'; v{2} = randn(21,1);

% Subdivision Mask: 2Point, 4Point, Bspline, 2PointHermite, 4PointHermite, etc. 
% A = MakeMask1D('BSpline_Centered', 3);
A = MakeMask1D('4Point',1/16);

% Dilation Matrix
M = [2];

% Perform subdivision
Fine_v = Subdivide(A, M, v, NumLevels);

% Visualize the results
SubdivisionPlot(Fine_v, M, NumLevels);