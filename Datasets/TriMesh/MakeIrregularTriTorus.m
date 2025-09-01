function t = MakeIrregularTriTorus(m,n,r,R)
% MakeTriTorus -- make a triangular mesh out of a torus
%  Usage
%    mesh = MakeTriTorus(m,n[,r])
%  Inputs
%    m       number of vertices in the `small circle' direction
%    n       number of vertices in the `big circle' direction
%    r,R     radii of minor and major circles, default r=1, R=sqrt(2)
%  Outputs
%    mesh    mesh{1}: order 0 jet (i.e. vertex position) list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

if nargin==2
    r=1; R=sqrt(2); % Clifford torus
end
du = (2*pi/m); dv = (2*pi/n);
t{1}=[]; t{2}=[]; t{3}=[];

mn=m*n;
for i=1:m
    for j=1:n
        % faces/neighbors (topology)
        cv=indIJ(i,j,m,n);
        
        if mod(i,2)==0
            t{2}=[t{2};
                [indIJ(i+1,j,m,n), cv, indIJ(i+1,j+1,m,n),]; % lower-right triangle
                [indIJ(i,j+1,m,n), indIJ(i+1,j+1,m,n), cv]; % upper-left triangle
                ];
        else
            if mod(j,2)==1
                t{2}=[t{2};
                    [indIJ(i+1,j,m,n), cv, indIJ(i+1,j+1,m,n),]; % lower-right triangle
                    [indIJ(i,j+1,m,n), indIJ(i+1,j+1,m,n), cv]; % upper-left triangle
                    ];
            else
                t{2}=[t{2};
                    [indIJ(i+1,j+1,m,n), indIJ(i+1,j,m,n), indIJ(i,j+1,m,n)]; % upper-right triangle
                    [cv, indIJ(i,j+1,m,n), indIJ(i+1,j,m,n)]; % lower-left triangle
                    ];
            end
        end
        
        % vertices/derivatives (geometry)
        u=(i-1)*du; v=(j-1)*dv;
        t{1}(cv,:,:)=[  (R+r*cos(u))*cos(v);  (R+r*cos(u))*sin(v);   r*sin(u)];
    end
end
t{3} = FindNeighbors(t{2},m*n);

function v=indIJ(i,j,m,n)
i=Mod(i,m);
j=Mod(j,n);
v=(i-1)*n+j;

function I=Mod(I, N)
I=mod(I-1,N)+1;

%
% Copyright (c) 2012. Thomas Yu
%
