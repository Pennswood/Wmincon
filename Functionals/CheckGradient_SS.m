% Specify the name of the functional here:
NameFun = 'WAVM_SS';
scheme = 'C2g0';

% g = 2;
% cmesh=MakeTriNTorus(g,'Coarse');

cmesh = MakeTetrahedron(3); cmesh{1} = normr(cmesh{1});

% cmesh = MakeIrregularTriTorus(5,5);
% numSub=1;
% for i=1:numSub, cmesh=TriSubdivision(cmesh,scheme); end
% cmesh{1} = cmesh{1} + .05*randn(size(cmesh{1}));
% cmesh = MakeTriTorus(5,8);
% cmesh{1} = cmesh{1} + .1*randn(size(cmesh{1}));

nv = length(cmesh{1});
dWD = zeros(nv,3);
dAD = zeros(nv,3);
dVD = zeros(nv,3);
dMD = zeros(nv,3);

mesh = Precompute_SS(cmesh,scheme,10^-8,10^-8);
[W,A,V,M,dW,dA,dV,dM] = WAVM_SS(mesh);

h = 10^-8;
for i=1:(nv*3), i
    pmesh = mesh;
    mmesh = mesh;
    pmesh{1}(i) = pmesh{1}(i) + h;
    mmesh{1}(i) = mmesh{1}(i) - h;
    [Wp,Ap,Vp,Mp,~,~,~,~] = WAVM_SS(pmesh);
    [Wm,Am,Vm,Mm,~,~,~,~] = WAVM_SS(mmesh);
    dWD(i) = (Wp-Wm)/(2*h);
    dAD(i) = (Ap-Am)/(2*h);
    dVD(i) = (Vp-Vm)/(2*h);
    dMD(i) = (Mp-Mm)/(2*h);
end
norm(dW-dWD, 'fro')/norm(dW,'fro')
norm(dA-dAD, 'fro')/norm(dA,'fro')
norm(dV-dVD, 'fro')/norm(dV,'fro')
norm(dM-dMD, 'fro')/norm(dM,'fro')

%
% Copyright (c) 2017 Thomas Yu
%
