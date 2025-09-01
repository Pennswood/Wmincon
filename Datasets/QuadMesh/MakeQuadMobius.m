function MobiusStrip = MakeQuadMobius(m,n)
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

dx = 2*pi/m; dy = 2/n;
x = linspace(0,2*pi,m+1);
y = linspace(-1,1,n+1);
[X,Y]=meshgrid(x,y);
Pts = [X(:), Y(:)];

NumPts = size(Pts,1);

Faces = [];
for i=0:(m-1), 
    for j=0:(n-1),
        ll = [i*dx, j*dy-1]; lr = [(i+1)*dx, j*dy-1];
        ul = [i*dx, (j+1)*dy-1]; ur = [(i+1)*dx, (j+1)*dy-1];
        D=Pts-repmat(ll,NumPts,1); i1=find(D(:,1).^2+D(:,2).^2<10*eps);
        D=Pts-repmat(lr,NumPts,1); i2=find(D(:,1).^2+D(:,2).^2<10*eps);
        D=Pts-repmat(ul,NumPts,1); i3=find(D(:,1).^2+D(:,2).^2<10*eps);
        D=Pts-repmat(ur,NumPts,1); i4=find(D(:,1).^2+D(:,2).^2<10*eps);
        Faces =[Faces; [i1 i2 i4 i3]];
    end, 
end

% number of quads. in the mesh is the number of faces in Faces above
% number of vertices is the number of pts in Pts less the ones from
% RightSidePts, since we are going to identify the left and right sides.
% Indices of the last (n+2) pts replaced by the indices of the first
% (n+2) pts


for ind = 1:(n+1),
    % replace vertex index (NumPts-(n+1)+ind) by ind
    ind_wrap = (NumPts-ind+1);
    IJ = find(Faces == ind_wrap);
    Faces(IJ) = ind;
end

MobiusStrip{2}=Faces;

NumVertices = NumPts - (n+1);
% Now calculate the coordinates of the vertices.
for ind = 1:NumVertices,
    u = Pts(ind,1); v = Pts(ind,2);
    MobiusStrip{1}(ind,:) = [ (2-v*sin(u/2))*sin(u), (2-v*sin(u/2))*cos(u), v*cos(u/2) ];
end

% 
% Copyright (c) 2004. Thomas P.Y. Yu
% 