function Map=LoopSubdivideMap(vl)

lmesh{1}=eye(sum(vl)-6);
lmesh{2}=Get1RingFaceList(vl);
lmesh{3}=FindNeighbors(lmesh{2},size(lmesh{1},1));

fmesh=TriSubdivision(lmesh,'Loop');

for i=1:4
    C0=Get1RingData(fmesh,i);
    Map{i}=fmesh{1}(C0,:);
end
