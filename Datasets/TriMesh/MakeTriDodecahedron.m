function Fmesh=MakeTriDodecahedron

mesh=MakeDodecahedron;
mulcenters=zeros(12,3);
for g=1:12
    center=[0,0,0];
    for i=1:5
        vertex=mesh{2}(g,i);
        center=center+mesh{1}(vertex,:);
    end
    center=center/5;
    mulcenters(g,:)=center;
end
Fmesh{1}=[mesh{1};mulcenters];

F=zeros(60,3);
counter=0;
for i=1:12
    for g=1:4
        counter=counter+1;
        F(counter,:)=[i+20,mesh{2}(i,g), mesh{2}(i,g+1)];
    end
    counter=counter+1;
    F(counter,:)=[i+20,mesh{2}(i,5), mesh{2}(i,1)];
end
Fmesh{2}=fliplr(F);
Fmesh{3}=FindNeighbors(Fmesh{2},32);