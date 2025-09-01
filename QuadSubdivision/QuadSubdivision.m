function fmesh=QuadSubdivision(cmesh,NameOfScheme)
% QuadJetSubdivision -- Subdivision for Quadrilateral Meshes
%  Usage
%    fmesh=QuadJetSubdivision(cmesh,r)
%  Inputs
%    cmesh         coarsh mesh
%    NameOfScheme  name of the subdivision scheme
%  Outputs
%    fmesh         fine mesh
% 

%  Note:
%    In this implementation, fmesh{3} -- the neighbor lists -- may not respect
%    the global orientation of the input mesh. Most of the time we do not
%    need this. It should not be hard to fix, see TriSubdivision.m.
% 

global VL FL NL EL EFL

%% prepare various lists related to connectivity
VL=cmesh{1}; FL=cmesh{2}; NL=cmesh{3};
nv=size(VL,1); nf=size(FL,1); ns=size(FL,2);
EI=GetEdgeLists(FL,nv); EL=EI{1}; EFL=EI{2}; %get EL and EFL
ne=size(EL,1);

fVL = [VL; zeros(ne+nf,size(VL,2),size(VL,3))];
fFL = zeros(4*nf,4);
NL((nv+1):(nv+ne+nf)) =  cell(ne+nf,1);

%% geometry

% on edges:
%  v1         v2  %
%   .----o----.   %
eval(['SubdivideEdge = @SubdivideEdge_' NameOfScheme ';']);
for e=1:ne
    cur=nv+e; 
    fVL(cur,:,:)=feval(SubdivideEdge,e);
end

% in faces:
%  v4    v3  %
%  |¯¯'¯¯|   %
%  '  o  '   %
%  |__,__|   %
%  v1    v2  %
eval(['SubdivideFace = @SubdivideFace_' NameOfScheme ';']);
for f=1:nf
    cur=nv+ne+f;  
    fVL(cur,:,:)=feval(SubdivideFace,f);
end

% on vertices:
eval(['SubdivideVertex = @SubdivideVertex_' NameOfScheme ';']);
for v=1:nv
    fVL(v,:,:)=feval(SubdivideVertex,v);
end

%% topology

% on edges
for e=1:ne
    cur=nv+e;
    v1=EL(e,1); v2=EL(e,2);
    NL{v1}=replace(NL{v1},v2,cur); % connect v1->cur
    NL{v2}=replace(NL{v2},v1,cur); % connect v2->cur
    NL{cur}=[v2 v1]; % connect new vertex to v2 and v1
end

% in faces
ss=1:ns; % all the sides
for f=1:nf
    cur=nv+ne+f; %new center vertex
    NL{cur}=[];
    for s=ss % get neighbors on each side
        v1=FL(f,s); v2=FL(f,mod(s,ns)+1);
        cv=intersect(NL{v1},NL{v2}); % get side vertex
        NL{cur}=[NL{cur} cv]; %connect center->side
        
        if length(NL{cv})==2
            NL{cv}=[NL{cv}(1) cur NL{cv}(2)]; % append to middle of NL
        elseif length(NL{cv})==3
            NL{cv}=[NL{cv}(1) cur NL{cv}([3 2])]; % replace second position and flip orientation of NL
        end   
    end
    % store each sub-face in the fFL
    fFL(4*(f-1)+(1:4),:)=[FL(f,ss)' NL{cur}(ss)' repmat(cur,ns,1) NL{cur}(mod(ss+2,ns)+1)'];
    NL{cur}=NL{cur}([2 3 4 1]); % watch this carefully...
end

% assign new JL, FL, and NL
fmesh{1}=fVL; fmesh{2}=fFL; fmesh{3}=NL;

clear VL FL NL EL EFL

%% aux
function array=replace(array,old,new)
array(find(array==old))=new;

% 
% Copyright (c) 2005. Kyle McDonald and Thomas P.Y. Yu
%