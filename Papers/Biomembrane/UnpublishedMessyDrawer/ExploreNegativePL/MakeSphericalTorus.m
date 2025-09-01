function t = MakeSphericalTorus(m,n,ep,flattened)
% MakeSphericalTorus -- make a "spherical torus"
%  Usage
%    mesh = MakeSphericalTorus(m,n,ep)
%  Inputs
%    m       number of vertices in the `small circle' direction
%    n       number of vertices in the `big circle' direction
%    ep      size of hole, a small number e.g. 0.1
%
%  Outputs
%    mesh    mesh{1}: vertex list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

if nargin==3, flattened=0; end

du = (2*pi/m); dv = (2*pi/n);
ep = ep*du;

t{1}=[]; t{2}=[]; t{3}=[];

for i=1:m
    for j=1:n
        % faces/neighbors (topology)
        cv=indIJ(i,j,m,n);
        t{2}=[t{2};
            [cv, indIJ(i+1,j+1,m,n), indIJ(i+1,j,m,n)]; % lower-right triangle
            [cv, indIJ(i,j+1,m,n), indIJ(i+1,j+1,m,n)]; % upper-left triangle
            ];
        t{3}{cv}=[indIJ(i+1,j,m,n), indIJ(i+1,j+1,m,n), ...
            indIJ(i,j+1,m,n), indIJ(i-1,j,m,n), ...
            indIJ(i-1,j-1,m,n), indIJ(i,j-1,m,n)];
       
        u=(i-1)*du;
        v=(j-1)*dv;

        uu = u*(pi-2*ep)/(2*pi*(1-(1/m)))+ep;
  
%         uu = u/(2*(1-1/m));
%         
%         if i==1
%             uu=ep;
%         elseif i==m
%             uu=pi-ep;
%         end
        
        vij =  [ sin(uu)*cos(v); sin(uu)*sin(v); cos(uu)];
        
        t{1}(cv,:)=vij;
    end
end

if flattened
    p = [0 0 1]; rsq=2; % center and raidus square of the inversion sphere
    for i=1:length(t{1})
        v = t{1}(i,:)-p;
        t{1}(i,:) = p + rsq*v/dot(v,v);
    end
end

function v=indIJ(i,j,m,n)
i=Mod(i,m);
j=Mod(j,n);
v=(i-1)*n+j;

function I=Mod(I, N)
I=mod(I-1,N)+1;

%
% Copyright (c) 2017. Thomas Yu, Patrick Brogan
%
