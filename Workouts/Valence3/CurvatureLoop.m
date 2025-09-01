% Curvature of Loop surfaces at EVs of valence=3
cmesh = MakeTetrahedron; % MakeIcosahedron;
% Build adjacency lists
nv=size(cmesh{1},1);
cmesh{3}=FindNeighbors(cmesh{2},nv);
center = sum(cmesh{1})/4;
for i=1:4, cmesh{1}(i,:) = cmesh{1}(i,:) - center; end

cmesh = TriSubdivision(cmesh,'Loop');
for i = 1:size(cmesh{1},1),
    cmesh{1}(i,:) = cmesh{1}(i,:)/norm(cmesh{1}(i,:));
end
for i = 5:size(cmesh{1},1),
    cmesh{1}(i,:) = cmesh{1}(i,:)*.7;
end

% Build adjacency lists
nv=size(cmesh{1},1); cmesh{3}=FindNeighbors(cmesh{2},nv);
NumSubdivision=5;

% %% Original Loop scheme: gives unbounded curvatures at a e.v. of valence 3
% %% Observe the scale of the colorbars, the max. grows with the subdivision
% %% level
% mesh = cmesh;
% figure, RenderMesh(mesh,0);
% for i=1:NumSubdivision,
%     mesh=TriSubdivision(mesh,'Loop');
%     if i>2,
%         cur = ComputeDiscreteCurvatures(mesh);
%         figure, 
%         subplot(1,2,1), RenderMesh(mesh,2,cur(:,1)); % discrete mean
%         subplot(1,2,2), RenderMesh(mesh,2,cur(:,2)); % discrete gaussian
%     end
% end

%% Modified Loop scheme: gives bounded curvatures at a e.v. of valence 3
mesh = cmesh;
% mesh = PreconditionOrder1Jets_Tri(mesh);
for i=1:NumSubdivision, i
    NameOfScheme = 'M1Loop'; % '10Point'; % 'JSSr1Loop'; % 'MButterfly'; %  % 
    mesh=TriSubdivision(mesh,NameOfScheme);
    if i>2,
        tic, cur = ComputeDiscreteCurvatures(mesh); toc,
%         figure, 
%         subplot(1,2,1), RenderMesh(mesh,2,cur(:,1)); % discrete mean
%         subplot(1,2,2), RenderMesh(mesh,2,cur(:,2)); % discrete gaussian
    end
end
figure, RenderMesh(mesh,1); hold on, RenderMesh(cmesh,0);
figure, tic, RenderMesh(mesh,2,cur(:,1)); hold on, RenderMesh(cmesh,0); toc
