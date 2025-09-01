function t = MakeTriCliffordTorus(m,n,a,CONFORMAL_PAR)
% MakeTriTorus -- make a triangular mesh out of a torus
%  Usage
%    mesh = MakeTriCliffordTorus(m,n,a)
%  Inputs    
%    m       number of vertices in the `small circle' direction
%    n       number of vertices in the `big circle' direction
%    a       inversion center (a=0 gives the surface of revolution Clifford
%                              torus, a->sqrt(2)-1 gives a round sphere)
%  Outputs
%    mesh    mesh{1}: vertex list
%            mesh{2}: face list
%            mesh{3}: neighbor list
% 

if nargin<3, a=0; end
if (a<0 || a>sqrt(2)-1)
    warning('It is enough to use an ''a'' in [0,sqrt(2)-1) to get all the different Clifford tori.');
end
if ~exist('CONFORMAL_PAR','var')
    CONFORMAL_PAR = false; 
end

if CONFORMAL_PAR
    du = (2*pi/m); dv = (2*pi/n);
    t{1}=[]; t{2}=[]; t{3}=[];
    
    sm = sparse(m*n,m*n);
    
    for i=1:m
        for j=1:n
            % faces/neighbors (topology)
            cv=indIJ(i,j,m,n);
            
            u=(i-1)*du;
            v=(j-1)*dv;
            
            % a conformal parametrization of the Clifford torus
            t{1}(cv,:)=  [cos(u); sin(u); cos(v)]/(sqrt(2)-sin(v));
            %
            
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
            % spring constants associated to the square torus:
            sm(cv,indIJ(i+1,j+1,m,n)) = 0;
            sm(indIJ(i+1,j+1,m,n),cv) = 0;
            
            sm(cv,indIJ(i+1,j,m,n)) = m/n;
            sm(indIJ(i+1,j,m,n),cv) = m/n;
            
            sm(cv,indIJ(i,j+1,m,n)) = n/m;
            sm(indIJ(i,j+1,m,n),cv) = n/m;
        end
    end
    
    EL = GetEdgeLists(t{2},size(t{1},1));
    sc = zeros(length(EL{1}),1);
    for i=1:length(EL{1})
        sc(i) = sm(EL{1}(i,1),EL{1}(i,2));
    end
    t{4}=EL;
    t{5}=sc;
    %
    % apply a special conformal transformation i \circ t_[a,0,0] \circ i to the
    % vertices
    t{1}=bsxfun(@rdivide,t{1},sum(t{1}.^2, 2));
    t{1}=bsxfun(@plus,t{1},[a,0,0]);
    t{1}=bsxfun(@rdivide,t{1},sum(t{1}.^2, 2));
else
    % Original implementation based on MakeTriTorus.
    % The parameterization is not conformal.
    %
    t = MakeTriTorus(m,n,1,sqrt(2));
    % apply a special conformal transformation i \circ t_[a,0,0] \circ i to the
    % vertices
    t{1}=bsxfun(@rdivide,t{1},sum(t{1}.^2, 2));
    t{1}=bsxfun(@plus,t{1},[a,0,0]);
    t{1}=bsxfun(@rdivide,t{1},sum(t{1}.^2, 2));
end

function v=indIJ(i,j,m,n)
i=Mod(i,m);
j=Mod(j,n);
v=(i-1)*n+j;

function I=Mod(I, N)
I=mod(I-1,N)+1;

% 
% Copyright (c) 2017. Thomas Yu
% 