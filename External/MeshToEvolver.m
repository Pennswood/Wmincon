function MeshToEvolver(cmesh)
% get vertex list and face list and edge list
V = cmesh{1};
F = cmesh{2};
E = cmesh{4}{1};
% create mesh datafile
[fileID,errmsg] = fopen('mesh.fe','w');

fprintf(fileID,'parameter h_zero = 0.0\n');
fprintf(fileID,'quantity nsq energy method normal_sq_mean_curvature global\n');
% Write out vertices
fprintf(fileID,'vertices\n');
for i=1:length(V)
    fprintf(fileID,'%d %4.16f %4.16f %4.16f\n',i,V(i,1),V(i,2),V(i,3));
end

%Write out edges
fprintf(fileID,'edges\n');
for i=1:length(E)
    fprintf(fileID,'%d %d %d\n',i,E(i,1),E(i,2));
end

%Write out faces
fprintf(fileID,'faces\n');
for i=1:length(F)
    v1 = F(i,1); v2 = F(i,2); v3 = F(i,3);
    [index,~] = ismember(E,[v1 v2],'rows');
    e1i = find(index==1);
    if isempty(e1i==1)
        [index,~] = ismember(E,[v2 v1],'rows');
        e1i = -find(index==1);
    end
    
    [index,~] = ismember(E,[v2 v3],'rows');
    e2i = find(index==1);
    if isempty(e2i==1)
        [index,~] = ismember(E,[v3 v2],'rows');
        e2i = -find(index==1);
    end
    
    [index,~] = ismember(E,[v3 v1],'rows');
    e3i = find(index==1);
    if isempty(e3i==1)
        [index,~] = ismember(E,[v1 v3],'rows');
        e3i = -find(index==1);
    end

    fprintf(fileID,'%d %d %d %d\n',i,e1i,e2i,e3i);
end
