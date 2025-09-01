clear all

for g = 2:3
    cmesh=MakeTriNTorus(g,'Coarse'); % three versions available, using the default one here
    % perturb the vertices a little bit to avoid the singularity in the Bobenko
    % Willmore energy
    cmesh{1} = cmesh{1} + .01*randn(size(cmesh{1}));
    figure, RenderMesh(cmesh); drawnow
    
    % [Vopt] = Wmincon_PL(cmesh,[],[],'Bobenko','granso',[],'Area');
    % cmesh{1} = Vopt;
    scheme = 'Bobenko';
    [Vopt,output] = Wmincon_PL(cmesh,[],[],scheme,'granso');
    cmesh{1} = Vopt;
    
    figure, RenderMesh(cmesh); drawnow
end

% We tried g=1,2,3,4 and in each case we got a sphere like PL surface with
% Bobenko W-energy ~4pi. 

