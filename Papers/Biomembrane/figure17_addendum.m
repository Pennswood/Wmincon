clear all

scheme='Loop';
solver='granso'; % 'snopt';

for g = 4:4 % the same code should for work for higher genus
    
    for SYMM = {'D2h','D3h'}
        if strcmp(SYMM,'D2h')
            % Button surface: D_{2h}-symmetric Lawson \xi_{2,1} surface
            cmesh=MakeTriNTorus(g,'LowValence');
            cmesh{1}(:,1) = cmesh{1}(:,1)*g; % needed to approach the global minimizer
            % cmesh=MakeTriNTorus(g,'Coarse'); % does not have D_{2h}-symmetry
        elseif strcmp(SYMM,'D3h')
            % D_{3h}-symmetric Lawson \xi_{2,1} surface
            cmesh = MakeDoubleSphereDg1h(g); % works for g>=2
        end
        
        for j=1:2
            cmesh=TriSubdivision(cmesh,scheme);
            [Vopt] = Wmincon_SS(cmesh,[],[],scheme,10^-9,10^-9,solver);
            cmesh{1} = Vopt;
            figure, RenderMesh(cmesh,10);
            cmesh_fine = cmesh;
            for i=1:2, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
            hold on, RenderMesh(cmesh_fine,1), drawnow
            [W,A,V,M,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh,'Loop',10^-10,10^-10)); W
            eval(sprintf('save cmesh_%s_g%d_level%d cmesh', SYMM{1}, g, j-1));
        end
    end
    
end
% Comment: at higher genus, some long triangles develop near the small
% holes. The symmetry is slightly broken, probably because of floating point
% errors.