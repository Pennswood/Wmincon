function fmesh = LoopVecFieldSubdivision(cmesh)
% LoopVecFieldSubdivision -- Vector Field Subdivision on Loop Subdivision Surfaces
%  Usage
%    [fmesh, FVecField]= LoopVecFieldSubdivision(cmesh, CVecField)
%  Inputs
%    cmesh         coarse mesh    
%  Outputs
%    fmesh         fine mesh


global VL FL NL EL EFL VecFieldL

%% prepare various lists related to connectivity
VL=cmesh{1}; FL=cmesh{2}; NL=cmesh{3}; VecFieldL=cmesh{4};
nv=size(VL,1); [nf,ns]=size(FL);
EI=GetEdgeLists(FL,nv); EL=EI{1}; EFL=EI{2}; % get EL and EFL
ne=length(EL);

fVL = [VL; zeros(ne,size(VL,2),size(VL,3))];
fFL = zeros(4*nf,3);
NL((nv+1):(nv+ne)) =  cell(ne,1);
fVecFieldL = [VecFieldL; zeros(ne,size(VecFieldL,2),size(VecFieldL,3))];

%% geometry
% on edges:
%  v1         v2  %
%   .----o----.   %
for e=1:ne
    cur=nv+e; % inserted vertex
    temp=LoopVecFieldSubdivideEdge(e);
    fVL(cur,:,:)=temp{1};
    fVecFieldL(cur,:,:)=temp{2};
end

% on vertices:
for v=1:nv,
    temp=LoopVecFieldSubdivideVertex(v);
    fVL(v,:,:)=temp{1};
    fVecFieldL(v,:,:)=temp{2};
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
    v1=EL(e,1); v2=EL(e,2); % end points
    %%
    f1=FL(EFL(v1,v2),:);
    cv1=setxor([v1 v2],f1); % vertex completing the (required) face 1
    NL{cur}=[v2 EVL(v2,cv1) EVL(v1,cv1) v1]; % add all the face 1 vertices
    %%
    if EFL(v2,v1)~=0, % if there's a second face
        f2=FL(EFL(v2,v1),:); % get its vertices
        cv2=setxor([v1 v2],f2); % vertex completing the (optional) face 2
        NL{cur}=[NL{cur} EVL(v1,cv2) EVL(v2,cv2)]; % two extra vertices from face 2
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

% assign new VL, FL, NL and VecFieldL
fmesh{1}=fVL; fmesh{2}=fFL; fmesh{3}=NL; fmesh{4}=fVecFieldL;

clear VL FL NL EL EFL VecFieldL

%% aux
function array=replace(array,old,new) % replaces old value with new value in an array
array(find(array==old))=new;

function array=shift(array) % shift the front element to the back
array=array([2:end 1]);

% 
% Copyright (c) 2007 Gang Xie and Thomas P.Y. Yu
% 