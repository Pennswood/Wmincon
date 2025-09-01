function MobiusStrip = MakeTriMobius(m,n,EV)
% MakeTriMobius -- Make a triangulated Mobius strip
%  Usage
%    Mobius = MakeTriMobius(m,n,EV)
%  Input
%    m,n           discretization parameters
%    EV            EV=0 if a regularly triangulated Mobius strip is desired
%                  (so no extraordinary interior vertices in the resulted mesh),
%                  EV=1 for a irregularly triangulated Mobius strip
%                  optional, default=0
%  Output
%    Mobius        triangulated Mobius strip
%                   Mobius{1}: vertex list, (mn) x 3 array
%                   Mobius{2}: face list              
% 

% suggestion: makes m>n, say m = 3n.

%
% X(u,v) = [ (2-v sin(u/2)) sin(u), (2-v sin(u/2)) cos(u), v cos(u/2) ],
%  0<u<2pi, -1<v<1.
% 

if nargin==2,
    EV = 0;
end

dx = 2*pi/m; dy = 2/n;
x = linspace(0,2*pi,m+1);
y = linspace(-1,1,n+1);
[X,Y]=meshgrid(x,y);
Pts = [X(:), Y(:)];

NumPts = size(Pts,1);

if EV
    TRIs = delaunay(Pts(:,1),Pts(:,2));
    % this triangulation will not be the most 'natural' triangulation,
    % hence producing some extraordinary vertices, as desired.
    % a problem with the Matlab delaunay() function is that the
    % triangles are not listed in a consistent orientation
else % use the `3-directional grid' triangulation, all interior vertices will have valence 6.
    TRIs = [];
    for i=0:(m-1), for j=0:(n-1),
          ll = [i*dx, j*dy-1]; lr = [(i+1)*dx, j*dy-1];
          ul = [i*dx, (j+1)*dy-1]; ur = [(i+1)*dx, (j+1)*dy-1];
          D=Pts-repmat(ll,NumPts,1); i1=find(D(:,1).^2+D(:,2).^2<10*eps);
          D=Pts-repmat(lr,NumPts,1); i2=find(D(:,1).^2+D(:,2).^2<10*eps);
          D=Pts-repmat(ul,NumPts,1); i3=find(D(:,1).^2+D(:,2).^2<10*eps);
          D=Pts-repmat(ur,NumPts,1); i4=find(D(:,1).^2+D(:,2).^2<10*eps);
          TRIs =[TRIs; [i1 i4 i2]; [i1 i3 i4]];
    end, end
end

DEBUG = 0;
if DEBUG % visualize the triangulation used for [0,2pi]x[-1,1]
    triplot(TRIs, Pts(:,1),Pts(:,2));
end

% number of triangles in the mesh is the number of triangles in tri above
% number of vertices is the number of pts in Pts less the ones from
% RightSidePts, since we are going to identify the left and right sides.
% Indices of the last (n+2) pts replaced by the indices of the first
% (n+2) pts


for ind = 1:(n+1)
    % replace vertex index (NumPts-(n+1)+ind) by ind
    ind_wrap = (NumPts-ind+1);
    IJ = find(TRIs == ind_wrap);
    TRIs(IJ) = ind;
end

MobiusStrip{2}=TRIs;

NumVertices = NumPts - (n+1);
% Now calculate the coordinates of the vertices.
for ind = 1:NumVertices
    u = Pts(ind,1); v = Pts(ind,2);
    MobiusStrip{1}(ind,:) = [ (2-v*sin(u/2))*sin(u), (2-v*sin(u/2))*cos(u), v*cos(u/2) ];
end

MobiusStrip{3} = FindNeighbors(MobiusStrip{2},size(MobiusStrip{1},1));

% 
% Copyright (c) 2004. Thomas P.Y. Yu
% 