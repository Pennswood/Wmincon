function fmesh=TriSubdivision(cmesh,NameOfScheme)
% TriSubdivision -- Subdivision for Triangle Meshes
%  Usage
%    fmesh=TriSubdivision(cmesh,NameOfScheme)
%  Inputs
%    cmesh         coarsh mesh
%    NameOfScheme  name of the subdivision scheme
%  Outputs
%    fmesh         fine mesh
%

global VL FL NL EL EFL

%% prepare various lists related to connectivity
VL=cmesh{1}; FL=cmesh{2}; NL=cmesh{3};
nv=size(VL,1); [nf,ns]=size(FL);
EI=GetEdgeLists(FL,nv); EL=EI{1}; EFL=EI{2}; % get EL and EFL
ne=length(EL);

fVL = [VL; zeros(ne,size(VL,2),size(VL,3))];
fFL = zeros(4*nf,3);
NL((nv+1):(nv+ne)) =  cell(ne,1);

%% geometry
% on edges:
%  v1         v2  %
%   .----o----.   %
eval(['SubdivideEdge = @SubdivideEdge_' NameOfScheme ';']);
for e=1:ne
    cur=nv+e; % inserted vertex
    fVL(cur,:,:)=feval(SubdivideEdge,e);
    % Matlab 7.x users can change the line above to
    % fVL(cur,:,:)=SubdivideEdge(e);
end

% on vertices:
eval(['SubdivideVertex = @SubdivideVertex_' NameOfScheme ';']);
for v=1:nv
    fVL(v,:,:)=feval(SubdivideVertex,v);
end

%% topology: neighbor lists
% pass 1: split edges by resetting end point fNLs
EVL=sparse(nv,nv); % edge->vertex list: given end points, find the middle
for e=1:ne
    cur=nv+e; % new middle vertex
    v1=EL(e,1); v2=EL(e,2); % end points
    NL{v1}=replace(NL{v1},v2,cur); % connect v1->cur
    NL{v2}=replace(NL{v2},v1,cur); % connect v2->cur
    EVL(v1,v2)=cur;
    EVL(v2,v1)=cur; % memory - sacrificed to the cpu
end

% pass 2: with all the edges split, set the fNL of the new vertices
for e=1:ne
    cur=nv+e;
    v1=EL(e,1); v2=EL(e,2);
    %%
    f1=FL(EFL(v1,v2),:);
    flipped = mod(find(v1==f1)+1,3) ~= find(v2==f1);
    cv1=setxor([v1 v2],f1); % vertex completing the (required) face 1
    NL{cur}=[v2 EVL(v2,cv1) EVL(v1,cv1) v1]; % add all the face 1 vertices
    %%
    if EFL(v2,v1)~=0 % if there's a second face
        f2=FL(EFL(v2,v1),:); % get its vertices
        cv2=setxor([v1 v2],f2); % vertex completing the (optional) face 2
        NL{cur}=[NL{cur} EVL(v1,cv2) EVL(v2,cv2)]; % two extra vertices from face 2
    end
    % make neighbor list respects global orientation
    if flipped
        NL{cur} = fliplr(NL{cur});
    end
end

%% topology: fine face lists
for f=1:nf
    cf=FL(f,:);
    newv=[EVL(cf(1),cf(2)),EVL(cf(2),cf(3)),EVL(cf(3),cf(1))]; % new vertices
    fFL(4*f-3,:)=newv; % define center triangle
    for i=1:3 % with each side/edge of the face
        fFL(4*f-3+i,:)=[cf(i) newv([1 3])]; % define "corner" triangle
        newv=shift(newv);
    end
end

% assign new VL, FL, and NL
fmesh{1}=fVL; fmesh{2}=fFL; fmesh{3}=NL;

clear VL FL NL EL EFL

%% aux
function array=replace(array,old,new) % replaces old value with new value in an array
array(find(array==old))=new;

function array=shift(array) % shift the front element to the back
array=array([2:end 1]);

% 
% Modifed by Patrick Brogan and Thomas Yu on 9/24/2018:
% When the input coarse mesh is oriented, the subdivided mesh
% would have a face list that is consistently oriented as the coarse mesh.
% However, in an older version of this code, the neighbor-list of the 
% subdivided mesh may NOT be oriented the same way.
% In this version, we add code to fix this problem. The same feature has
% not been implemented in QuadSubdivision().
%
% Copyright (c) 2005. Kyle McDonald and Thomas P.Y. Yu
%