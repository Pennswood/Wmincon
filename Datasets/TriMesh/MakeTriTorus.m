function t = MakeTriTorus(m,n,r,R,CS)
% MakeTriTorus -- make a triangular mesh out of a torus
%  Usage
%    mesh = MakeTriTorus(m,n[,r,R])
%  Inputs    
%    m       number of vertices in the `small circle' direction
%    n       number of vertices in the `big circle' direction
%    r,R     radii of minor and major circles, default r=1, R=sqrt(2)
%  Outputs
%    mesh    mesh{1}: order 0 jet (i.e. vertex position) list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

if nargin<5, CS = false; end

if nargin==2
    r=1; R=sqrt(2); % Clifford torus
end
du = (2*pi/m); dv = (2*pi/n);
t{1}=[]; t{2}=[]; t{3}=[];

sm = sparse(m*n,m*n);

for i=1:m
    for j=1:n
        % faces/neighbors (topology)
        cv=indIJ(i,j,m,n);
        
        u=(i-1)*du;
        v=(j-1)*dv;

        t{1}(cv,:)=  [(R+r*cos(u))*cos(v); (R+r*cos(u))*sin(v); r*sin(u)];
        t{2}=[t{2};
            [cv, indIJ(i+1,j+1,m,n), indIJ(i+1,j,m,n)]; % lower-right triangle
            [cv, indIJ(i,j+1,m,n), indIJ(i+1,j+1,m,n)]; % upper-left triangle
            ];
        % neighbor lists    
        t{3}{cv}=[indIJ(i+1,j,m,n), indIJ(i+1,j+1,m,n), ...
            indIJ(i,j+1,m,n), indIJ(i-1,j,m,n), ...
            indIJ(i-1,j-1,m,n), indIJ(i,j-1,m,n)];
        
        % This set up something called the "spring constant" associated to
        % each edge. It is connected to a conformal structure
        % assigned to the torus. 
        if CS
            % spring constants associated to the square torus:
            sm(cv,indIJ(i+1,j+1,m,n)) = 0;
            sm(indIJ(i+1,j+1,m,n),cv) = 0;
            
            sm(cv,indIJ(i+1,j,m,n)) = m/n;
            sm(indIJ(i+1,j,m,n),cv) = m/n;
            
            sm(cv,indIJ(i,j+1,m,n)) = n/m;
            sm(indIJ(i,j+1,m,n),cv) = n/m;
        end
    end
end

if CS
    EL = GetEdgeLists(t{2},size(t{1},1));
    sc = zeros(length(EL{1}),1);
    for i=1:length(EL{1})
        sc(i) = sm(EL{1}(i,1),EL{1}(i,2));
    end
    t{4}=EL;
    t{5}=sc;
end

function v=indIJ(i,j,m,n)
i=Mod(i,m);
j=Mod(j,n);
v=(i-1)*n+j;

function I=Mod(I, N)
I=mod(I-1,N)+1;

% 
% Copyright (c) 2012. Thomas Yu
% 

