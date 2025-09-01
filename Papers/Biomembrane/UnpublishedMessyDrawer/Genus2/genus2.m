clear all

scheme='Loop';

InitialMesh = 1;

if InitialMesh == 1
    cmesh = MakeDoubleSphereD3;
elseif InitialMesh == 2
    cmesh = MakeDoubleSphereS4Genus2;
elseif InitialMesh == 3
    cmesh=MakeTriNTorus(2,'LowValence');
    cmesh{1}(:,3) = cmesh{1}(:,3)/2;
end
for i=1:1, cmesh=TriSubdivision(cmesh,scheme); end

% see Fig 3 of "Conformal Degeneracy and Conformal Diffusion of Vesicles"
% by Julicher, Seifert and Lipowsky
% v0 = 0.55; m0 = 1.14; % D2h symmetry (like a button)
% v0 = 0.55; m0 = 1.07; % C2v symmetry 
v0 = 0.55; m0 = 1.02; % D3h symmetry (like a double sphere)
% v0 = 0.55; m0 = []; % D3h symmetry (like a double sphere) (not in JSL paper)
[Vopt] = Wmincon_SS(cmesh,v0,m0,scheme,10^-9,10^-9,'snopt');
cmesh{1} = Vopt;
