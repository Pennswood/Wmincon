clear all

scheme='Loop';
solver = 'granso';
% solver='snopt';

g = 2; % the same code should for work for higher genus

c=0; % Figure 18 (a)-(f)
for SYMM = {'D2h','D3h'}
    if strcmp(SYMM,'D2h')
        % Button surface: D_{2h}-symmetric Lawson \xi_{2,1} surface
        cmesh=MakeTriNTorus(g,'LowValence');
        cmesh{1}(:,1) = cmesh{1}(:,1)*g; % needed to approach the global minimizer
        % cmesh=MakeTriNTorus(g,'Coarse'); % this g-hole torus does not have D_{2h}-symmetry
    elseif strcmp(SYMM,'D3h')
        % D_{3h}-symmetric Lawson \xi_{2,1} surface
        cmesh = MakeDoubleSphereDg1h(g);
    end
    
    for j=1:2, c=c+1;
        cmesh=TriSubdivision(cmesh,scheme);
        [Vopt] = Wmincon_SS(cmesh,[],[],scheme,10^-9,10^-9,solver);
        cmesh{1} = Vopt;
        figure, RenderMesh(cmesh,10);
        cmesh_fine = cmesh;
        for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
        hold on, RenderMesh(cmesh_fine,1), drawnow
        [W,A,V,M,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh,'Loop',10^-10,10^-10)); W
        eval(sprintf('save cmesh%d cmesh', c));
    end
end

% % Figure 18 (b') and (c')
% solver = 'fmincon';
% for SYMM = {'D3h'} % {'D2h','D3h'}
%     if strcmp(SYMM,'D2h')
%         % Button surface: D_{2h}-symmetric Lawson \xi_{2,1} surface
%         cmesh=MakeTriNTorus(g,'LowValence');
%         cmesh{1}(:,1) = cmesh{1}(:,1)*g; % needed to approach the global minimizer
%         % cmesh=MakeTriNTorus(g,'Coarse'); % this g-hole torus does not have D_{2h}-symmetry
%     elseif strcmp(SYMM,'D3h')
%         % D_{3h}-symmetric Lawson \xi_{2,1} surface
%         cmesh = MakeDoubleSphereDg1h(g);
%     end
%     
%     for j=1:2, c=c+1;
%         cmesh=TriSubdivision(cmesh,scheme);
%         [Vopt] = Wmincon_SS(cmesh,[],[],scheme,10^-9,10^-9,solver);
%         cmesh{1} = Vopt;
%         figure, RenderMesh(cmesh,10);
%         cmesh_fine = cmesh;
%         for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
%         hold on, RenderMesh(cmesh_fine,1), drawnow
%         [W,A,V,M,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh,'Loop',10^-10,10^-10)); W
%         eval(sprintf('save cmesh%d cmesh', c));
%     end
% end