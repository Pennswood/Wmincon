function t = MakePlanarTorus(m,n,rs,ep,ep2)
% MakePlanarTorus -- make a (m,n) torus that looks almost like a planar n-gon
%  Usage
%    mesh = MakePlanarTorus(m,n,rs)
%  Inputs
%    m       number of vertices in the `small circle' direction
%    n       number of vertices in the `big circle' direction
%    rs      rs(i), i=0,...,,m-1, is the radius of the i-th layer 
%  Outputs
%    mesh    mesh{1}: vertex list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

dv = (2*pi/n);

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
        
        if n==5
            if j==1
                vij=rs(i)*[x -y 0];
            elseif j==2
                vij=rs(i)*[x y 0];
            elseif j==3
                vij=rs(i)*[-1 ep 0];
            elseif j==4
                vij=rs(i)*[-ep 0 0];
            elseif j==5
                vij=rs(i)*[-1 -ep 0];
            end
        elseif n==4
            if i==1
                if j==1
                    vij= rs(i)*[-1/2 sqrt(3)/2 0];
                elseif j==2
                    vij= rs(i)*[-1/2 -sqrt(3)/2 0];
                elseif j==3
                    vij= rs(i)*[1 -ep 0];
                elseif j==4
                    vij= rs(i)*[1+ep 0 0];
                end
            elseif i==2
                if j==1
                    vij= rs(i)*[-1/2 sqrt(3)/2 0]-[ep2 0 0];
                elseif j==2
                    vij= rs(i)*[-1/2 -sqrt(3)/2 0]-[ep2 0 0];
                elseif j==3
                    vij= rs(i)*[1 -ep 0]-[ep2 0 0];
                elseif j==4
                    vij= rs(i)*[1+ep 0 0]-[ep2 0 0];
                end
            elseif i==3
                if j==1
                    vij= rs(i)*[-1/2 sqrt(3)/2 0]+[ep2 0 0];
                elseif j==2
                    vij= rs(i)*[-1/2 -sqrt(3)/2 0]+[ep2 0 0];
                elseif j==3
                    vij= rs(i)*[1 -ep 0]+[ep2 0 0];
                elseif j==4
                    vij= rs(i)*[1+ep 0 0]+[ep2 0 0];
                end
            end
%             if j==1
%                 vij= rs(i)*[1 0 0]; % rs(i)*[x -y 0];
%             elseif j==2
%                 vij= rs(i)*[-1/2 sqrt(3)/2 0]; % rs(i)*[x y 0];
%             elseif j==3
%                 vij= rs(i)*[-1/2-ep -sqrt(3)/2 0]; % rs(i)*[-1 ep 0];
%             elseif j==4
%                 vij= rs(i)*[-1/2 -sqrt(3)/2 0]; % rs(i)*[-1 -ep 0];
%             end
        end
        t{1}(cv,:)=vij;
    end
end

function v=indIJ(i,j,m,n)
i=Mod(i,m);
j=Mod(j,n);
v=(i-1)*n+j;

function I=Mod(I, N)
I=mod(I-1,N)+1;

% Earlier attempt #1, presented in NSF proposal:
% ep = ep*du;
%         l = (i-1)-(m-1)/2;
%         s = sign(l); l = abs(l);
%         if l==0, % assume m is odd
%             r=1;
%         else
%             r = ep-(ep/2)*(l-1)/((m-1)/2-1); % ep^abs(l);
%         end
%         vij =  [cos(dv*(j-1))*r ; sin(dv*(j-1))*r ; s*(1/3*ep)*(1-r)];

% Earlier attempt #2:
%         if j==1
%             vij = [1/2; sqrt(3)/2; 0]*r;
%         elseif j==n
%             vij = [1/2; -sqrt(3)/2; 0]*r;
%         elseif mod(j,2)==0
%             s=2*ep/(3-n); c=-ep*(1+n)/(3-n);
%             y = s*j+c;
%             vij = [-1; y; 0]*r;
%         else
%             if n==5, 
%                 y=0;
%             else
%                 s=2*ep/(5-n); c=ep*(1-n)/(5-n);
%                 y = s*j+c;
%             end
%             vij = [-ep; y; 0]*r;
%         end

%
% Copyright (c) 2017. Thomas Yu
%
