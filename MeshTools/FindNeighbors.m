function [NL,Valences]=FindNeighbors(FL,nv)
% FindNeighbors -- Find the vertex neighbor lists of all vertices. 
% 
%    NL=FindNeighbors(FL,nv)
%  Inputs
%    FL        face list of a mesh, typical mesh{2} in our mesh
%              data-structure
%    nv        number of vertices in the mesh
%  Outputs
%    NL        neighbor lists of the input mesh, typically assigned to
%              mesh{3} in our mesh data-structure
%  Comments
%    This routine runs in O(#Faces) time.
%    A typical usage of this function is:
%      mesh{3} = FindNeighbors(mesh{2},size(mesh{1},1))
% 

[m,n]=size(FL);

% init rl and NL array
for v=1:nv
    rl{v}=[];
    NL{v}=[];
end

% look for all surrounding vertices
for f=1:m
    for s=1:n
        v=FL(f,s);
        l=FL(f,mod(s+n-2,n)+1);
        r=FL(f,mod(s,n)+1);
        rl{v}=[rl{v}; r l];
    end
end

%% The following code should work just as well as Kyle's code.
% for v=1:nv
%     val=size(rl{v},1);
%     NL{v}=rl{v}(1,:); % start us off
%     rl{v}(1,:)=[];
%     for j=3:val
%         [row,col]=find(rl{v}==NL{v}(end));
%         if length(row)>1, error('Something is wrong in FindNeighbors().'); end
%         if col==1
%             NL{v}=[NL{v} rl{v}(row,2)];
%         else
%             NL{v}=[NL{v} rl{v}(row,1)];
%         end
%         rl{v}(row,:)=[];
%     end
%     if nargout==2, Valences(v)=val; end
% end

% and order them
for v=1:nv
    NL{v}=rl{v}(1,:); % start us off
    rl{v}(1,:)=[]; % done with that row
    
    cn=1;
    while(~isempty(rl{v}))        
        cr=rl{v}(cn,:); % current "near vertices" row
        l=NL{v}(1);
        r=NL{v}(length(NL{v})); % right side of list
        pl=find(cr==l); % match cur to left of NL
        pr=find(cr==r); % match cur to right of NL
        
        if(~isempty(pl)) % match on the left
            cv=cr((pl==1)+1); % flip if opp. side matches
            if(cv~=r) % don't loop around to right
                NL{v}=[cv NL{v}];
            end
            rl{v}(cn,:)=[]; % delete row
        elseif(~isempty(pr)) % match on the right
            cv=cr((pr==1)+1); % flip if opp. side matches
            if(cv~=l) % don't loop around to left
                NL{v}=[NL{v} cv];
            end
            rl{v}(cn,:)=[]; % delete row
        end
        
        cn=mod(cn,size(rl{v},1))+1; % next row
    end
    if nargout==2, Valences(v)=length(NL{v}); end
end

% Slightly modified by Thomas Yu

% 
% Copyright (c) 2005. Kyle McDonald
%