% Specify the name of the functional here:
NameFun = 'W_PL_Voronoi'

g = 2;
cmesh=MakeTriNTorus(g,'Coarse');
numSub=1;
% for i=1:numSub, cmesh=TriSubdivision(cmesh,'MidPoint'); end
cmesh{1} = cmesh{1} + .05*randn(size(cmesh{1}));
% cmesh = MakeTriTorus(5,8);
% cmesh{1} = cmesh{1} + .1*randn(size(cmesh{1}));

nv = length(cmesh{1});
dFD = zeros(nv,3);

eval(sprintf('[F,dF] = %s(Precompute_PL(cmesh));',NameFun))

h = 10^-5;
for i=1:(nv*3)
    pmesh = cmesh;
    mmesh = cmesh;
    pmesh{1}(i) = pmesh{1}(i) + h;
    mmesh{1}(i) = mmesh{1}(i) - h;
    eval(sprintf('[Fp,~] = %s(Precompute_PL(pmesh));',NameFun))
    eval(sprintf('[Fm,~] = %s(Precompute_PL(mmesh));',NameFun))
    dFD(i) = (Fp-Fm)/(2*h);
    % [dFD(i)-dF(i),dF(i)]
end
norm(dF-dFD, 'fro')/norm(dF,'fro')

%
% Copyright (c) 2017 Patrick Brogan and Thomas Yu
%
