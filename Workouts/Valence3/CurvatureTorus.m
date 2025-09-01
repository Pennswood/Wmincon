for m = [10, 20, 30], 
    mesh = MakeTriTorus(m,3*m,1); % MakeIcosahedron; % 
    % Build adjacency lists
    nv=size(mesh{1},1);
    mesh{3}=FindNeighbors(mesh{2},nv);
    
    cur = ComputeDiscreteCurvatures(mesh);
    figure, 
    subplot(1,2,1), RenderMesh(mesh,2,cur(:,1)); % discrete mean
    subplot(1,2,2), RenderMesh(mesh,2,cur(:,2)); % discrete gaussian
end