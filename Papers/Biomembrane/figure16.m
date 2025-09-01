clear all

% Try any one of the following initial mesh:
Init = 'Tetra';
if strcmp(Init,'Octa')
    % With D_{4} but not D_{4,h} symmetry (and definitely not the full octahedral symmetry)
    cmesh = MakeOctahedron(0);
    cmesh{1}(5:6,:) = [0 0 1.8; 0 0 -1]; % breaks the D_{4,h} symmetry
    for i=1:3, cmesh = TriSubdivision(cmesh,'MidPoint'); end
elseif strcmp(Init,'Tetra')
    % with D_3 but not the full tetrahedral symmetry
    cmesh = MakeTetrahedron(0);
    cmesh{1}(4,:) = [0,0,2];
    for i=1:3, cmesh = TriSubdivision(cmesh,'MidPoint'); end
end
figure, RenderMesh(cmesh), drawnow

s=0;
for solver = {'granso'} %,'snopt','fmincon'}
    s=s+1;
    
    % pear
    v0 = 0.8; m0 = 1.2;
    
    % C2g0
    [Vopt]= Wmincon_SS(cmesh, v0, m0, 'C2g0', 10^-9, 10^-9, solver);
    cmesh_C2g0 = cmesh; cmesh_C2g0{1} = Vopt;
    figure, RenderMesh(cmesh_C2g0,10);
    cmesh_fine = cmesh_C2g0;
    for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'C2g0'); end
    hold on, RenderMesh(cmesh_fine,1), drawnow
    [W(s,1),~,~,~,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh_C2g0,'C2g0',10^-9,10^-9)) % 20.4319 (GRANSO)
                                                                              % 20.4274 (SNOPT)
                                                                              % 20.4261 (fmincon)
    pause
    % Loop
    [Vopt]= Wmincon_SS(cmesh, v0, m0, 'Loop', 10^-9, 10^-9, solver);
    cmesh_Loop=cmesh; cmesh_Loop{1} = Vopt;
    figure, RenderMesh(cmesh_Loop,10);
    cmesh_fine = cmesh_Loop;
    for i=1:3, cmesh_fine=TriSubdivision(cmesh_fine,'Loop'); end
    hold on, RenderMesh(cmesh_fine,1), drawnow
    [W(s,2),~,~,~,~,~,~,~] = WAVM_SS(Precompute_SS(cmesh_Loop,'Loop',10^-9,10^-9)) % 20.4840 (GRANSO)
                                                                              % 20.4657 (SNOPT)
                                                                              % 20.4400 (fmincon)
    pause
    % PL
    lambda = 2; % parameter for harmonic energy penalization
    scheme = 'EffAreaCur';
    [Vopt] = Wmincon_PL(cmesh,v0,m0,scheme,solver,lambda);
    cmesh_PL=cmesh; cmesh_PL{1} = Vopt;
    figure, RenderMesh(cmesh_PL), drawnow
    m=Precompute_PL(cmesh_PL);
    W(s,3) = W_PL(m,scheme);
    [W(s,3), A_PL(m), HE_PL(m)/2] % 21.8876 7.5502 7.9600 (GRANSO)
                                  % 21.8737 7.5502 7.9630 (SNOPT)
                                  % 89.9319 10.7240 13.3739 (fmincon fails)
end
% NOTE:
% The tetrahedral initial mesh fails to give the pear result with fmincon and W_{EffAreaCur}
% W_{NormalCur} is not well-defined for either initial meshes
% C2g0 cannot be applied to the octahedral initial mesh.
