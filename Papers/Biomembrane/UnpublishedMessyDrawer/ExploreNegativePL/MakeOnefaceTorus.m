function t = MakeOnefaceTorus(m,n)

t{1}=[]; t{2}=[]; t{3}=[];

% assume m and n are odd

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
           
        % This one isn't right.
        %         e = Reduce(i,j);
        %         if e==3,
        %             t{1}(cv,:)=[1,1,0];
        %         elseif e==2
        %             t{1}(cv,:)=[1,0,0];
        %         elseif e==1
        %             t{1}(cv,:)=[0,0,0];
        %         end
        
        if mod(i,2)==1 && mod(j,2)==1
            t{1}(cv,:)=[0 0 0];
        elseif mod(i,2)==1 && mod(j,2)==0
            t{1}(cv,:)=[0 1 0];
        elseif mod(i,2)==0 && mod(j,2)==1
            t{1}(cv,:)=[1 0 0];
        else
            t{1}(cv,:)=[1 1 0];
        end
    end
end

function e = Reduce(I,J)
pq=[2 1; 1 2]\[1-I;1-J];
if norm(round(pq)-pq,inf)<100*eps,
    e=1; % return
end
pq=[2 1; 1 2]\[2-I;1-J];
if norm(round(pq)-pq,inf)<100*eps,
    e=2; % return
end
pq=[2 1; 1 2]\[2-I;2-J];
if norm(round(pq)-pq,inf)<100*eps,
    e=3; % return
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
