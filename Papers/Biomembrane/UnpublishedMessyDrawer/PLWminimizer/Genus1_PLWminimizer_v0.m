clear all

cmesh = MakeTriTorus(5,8);
% slevel = 1;
% for i=1:slevel, cmesh = TriSubdivision(cmesh,'MidPoint'); end

noise_level=0.1; % need a strong noise to break the symmetry of the torus
cmesh{1} = cmesh{1} + noise_level*randn(size(cmesh{1})); 

v0=0.85; % target reduced volume

scheme = 'EffAreaCur'; % try: 'HKS' 'NormalCur' 'EffAreaCur' 'MDSB' 'Bobenko'
%
FIX = 'Area'; % try also 'FirstFace6'

lambda = 1/2; % need a big enough harmonic energy penalization parameter
solver = 'fmincon'; % use fmincon for 'NormalCur' 'EffAreaCur'; see comments below
[Vopt] = Wmincon_PL(cmesh,v0,[],scheme,solver,lambda,FIX);
cmesh{1} = Vopt;

figure,
RenderMesh(cmesh)

% check the Lagrange multiplier condition using svd
[W,dW]=W_PL(Precompute_PL(cmesh),scheme);
[A,dA]=A_PL(Precompute_PL(cmesh));
[V,dV]=V_PL(Precompute_PL(cmesh));
svd([dW(:) dA(:) dV(:)])

% All 5 PL W-energies seem to work with the help of harmonic energy
% regularizaton. ('Bobenko' seems worst.)
% Parameters tried:  slevel=1 or 2, v0=0.85, lambda=2, FIX = 'Area'
% For 'MDSB' and 'Bobenko', the method appears to give an approximate Dupin 
% cyclide, but it is not clear if the method is convergent in any sense.
% 
% Whe using GRANSO and scheme='NormCur', the energy 
% fluctuates wildly in the course of optimization; fmincon() does not have 
% the same problem though. Somehow GRANSO fails when scheme='EffAreaCur'
% also.
% However, 'NormCur' and 'EffAreaCur' appear to give the best results when
% used together with fmincon().
