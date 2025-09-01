function [W, AreaE, VolE, M, dW, dAreaE, dVolE, dM] = WAVM_integrand(CD,B,BU,BV,BUU,BUV,BVV)
% WAVM_integrand -- Given the control data and the basis functions, evalualte 
%               the integrands of WAVM and their gradients
%  Usage
%    [W, AreaE, VolE, M, dW, dAreaE, dVolE, dM] = WAVM_integrand(CD,B,BU,BV,BUU,BUV,BVV)
%  Inputs
%    CD            control data(coefficients) of the basis functions
%    B,BU,etc.     basis functions and their derivatives
%  Outputs
%    W,dW,etc.     integrands of WAVM and their gradients w.r.t. CD
%    

nPts = size(B,3);

%% calculate the polynomial patch P and its derivatives
P = mtimesx(B,CD);
PU = mtimesx(BU,CD);
PV = mtimesx(BV,CD);
PUU = mtimesx(BUU,CD);
PUV = mtimesx(BUV,CD);
PVV = mtimesx(BVV,CD);

%% calculate the first and second fundamental form
E = sum(PU.*PU,2);                % E = <PU,PU>
F = sum(PU.*PV,2);                % F = <PU,PV>
G = sum(PV.*PV,2);                % G = <PV,PV>
n = cross(PU,PV,2);
% calculate the inner product with the normal vector n, instead of the
% unit normal vector n/|n| to simplify the calculation gradient
e1 = dot(PUU,n,2);                % e = <PUU, n/|n|> = e1/|n|
f1 = dot(PUV,n,2);                % f = f1/|n|
g1 = dot(PVV,n,2);                % g = g1/|n|

%% calculate the integrands of WAVM
top = e1.*G-2*f1.*F+g1.*E;        % H = (e.*G-2*f.*F+g.*E)/2(E.*G-F.^2)
bottom = 2*(E.*G-F.^2);           %   = (top/bottom)/|n|

AreaE = sum(n.*n,2).^(1/2);       % A = \int dA = \int |n| dUdV
VolE = dot(P,n,2)/3;                 % V = 1/3 * \int [x, y, z]*n/|n| dA = 1/3 * \int [x,y,z]*n dUdV
M = top./bottom;                  % M = \int H dA = \int H*|n| dUdV
                                  %   = \int top/bottom dUdV
W = M.^2./AreaE;                  % M = \int H^2 dA = \int H^2*|n| dUdV
                                  %   = \int (top/bottom)^2/|n| dUdV

%% calculate the gradients
dE = 2*mtimesx(BU,'t', PU);
dF = mtimesx(BU,'t', PV) + mtimesx(BV,'t', PU);
dG = 2*mtimesx(BV,'t', PV);
zero = zeros(size(BU,2),size(BU,1),size(BU,3));
dn{1} = [zero mtimesx(PV(1,3,:),BU,'t')-mtimesx(PU(1,3,:),BV,'t') mtimesx(PU(1,2,:),BV,'t')-mtimesx(PV(1,2,:),BU,'t')];
dn{2} = [-mtimesx(PV(1,3,:),BU,'t')+mtimesx(PU(1,3,:),BV,'t') zero -mtimesx(PU(1,1,:),BV,'t')+mtimesx(PV(1,1,:),BU,'t')];
dn{3} = [mtimesx(PV(1,2,:),BU,'t')-mtimesx(PU(1,2,:),BV,'t') mtimesx(PU(1,1,:),BV,'t')-mtimesx(PV(1,1,:),BU,'t') zero];

de1 = mtimesx(BUU,'t',n) + mtimesx(PUU(1,1,:),dn{1})...
    + mtimesx(PUU(1,2,:),dn{2}) + mtimesx(PUU(1,3,:),dn{3});
df1 = mtimesx(BUV,'t',n) + mtimesx(PUV(1,1,:),dn{1})...
    + mtimesx(PUV(1,2,:),dn{2}) + mtimesx(PUV(1,3,:),dn{3});
dg1 = mtimesx(BVV,'t',n) + mtimesx(PVV(1,1,:),dn{1})...
    + mtimesx(PVV(1,2,:),dn{2}) + mtimesx(PVV(1,3,:),dn{3});

dtop = mtimesx(e1, dG) + mtimesx(de1, G) ...
    - 2*(mtimesx(f1, dF) + mtimesx(df1,F)) ...
    + mtimesx(g1,dE) +mtimesx(dg1,E);
dbottom = 2*(mtimesx(dE,G) + mtimesx(E,dG) - 2*mtimesx(F,dF));

dAreaE = mtimesx(ones(1,1,nPts)./AreaE, ...
    mtimesx(n(1,1,:),dn{1}) + mtimesx(n(1,2,:),dn{2}) + mtimesx(n(1,3,:),dn{3}));
dVolE =  ([mtimesx(B,'t',n(1,1,:)) mtimesx(B,'t',n(1,2,:)) mtimesx(B,'t',n(1,3,:))]...
 + mtimesx(P(1,1,:), dn{1}) +  mtimesx(P(1,2,:), dn{2}) +  mtimesx(P(1,3,:), dn{3}))/3;
dM = mtimesx(dtop, ones(1,1,nPts)./bottom) - mtimesx(top./(bottom.^2),dbottom);
dW = mtimesx(2*M./AreaE, dM) - mtimesx(M.^2./AreaE.^2, dAreaE);

%%
% Copyright (c) 2013. Jingmin Chen and Andrew Zigerelli
%
