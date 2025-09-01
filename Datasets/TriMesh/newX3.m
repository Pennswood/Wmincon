cmesh=X3;
cmesh{3}=FindNeighbors(cmesh{2},size(cmesh{1},1));
cmesh1=cmesh;
% update vertex list
top=find(cmesh{1}(:,3)>0.6);
bottom=find(cmesh{1}(:,3)<0.15);
cmesh1{1}([top bottom],:)=[]; 
% update face list
[dummy,Ind,Ind1]=intersect(cmesh{1},cmesh1{1},'rows');
for i=1:size(top,1)
    [j,k]=find(cmesh1{2}==top(i));
    cmesh1{2}(j,:)=[];
    [j,k]=find(cmesh1{2}==bottom(i));
    cmesh1{2}(j,:)=[];
end
FL=cmesh1{2};
for i=1:length(Ind)
    temp=find(cmesh1{2}==Ind(i));
    FL(temp)=Ind1(i);
end
cmesh1{2}=FL;

% Make the cmesh close
t=linspace(0,2*pi,21);
x=cos(t); x(21)=[];
y=sin(t); y(21)=[];
tri=delaunay(x,y);

top=find(cmesh1{1}(:,3)>0.55);
left=find(cmesh1{1}(:,1)<0.5);
boundary{1}=intersect(top,left);
right=find(cmesh1{1}(:,1)>0.5);
boundary{2}=intersect(top,right);

bottom=find(cmesh1{1}(:,3)<0.25);
left=find(cmesh1{1}(:,1)<0.5);
boundary{3}=intersect(bottom,left);
right=find(cmesh1{1}(:,1)>0.5);
boundary{4}=intersect(bottom,right);

for i=1:4
    cmesh1{2}=[cmesh1{2};boundary{i}(tri)];
end
cmesh1{3}=[];
cmesh1{3}=FindNeighbors(cmesh1{2},size(cmesh1{1},1));
figure, RenderMesh(cmesh1,0)

cmesh=cmesh1;
cmesh{3}=FindNeighbors(cmesh{2},size(cmesh{1},1));

