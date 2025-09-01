function L2Expon = L2Smoothness(Mask, M, SumRuleOrder)
% L2Smoothness -- Compute the critical L^2 Sobolev exponent of a
%                 subdivision scheme
% Usage
%   L2Expon = L2Smoothness(Mask, M, SumRuleOrder)
% 
% Inputs
%   Mask          mask of subdivision
%   M             isotropic dilation matrix
%   SumRuleOrder  highest sum rule order satisfied by the scheme
% 
% Outputs
%   L2Expon       critical L^2 Sobolev exponent of the scheme (assuming
%                 the scheme is stable, suboptimal otherwise.)
%                 
% See Also:  MakeMask1D, MakeMask2D
% 
% Reference:
%  R. Q. Jia and Q. T. Jiang. Spectral analysis of the transition operator 
%  and its applications to smoothness analysis of wavelets. 
%  SIAM J. Matrix Anal. and Appl., 24(4):1071{1109, 2003. 
%

A{1}=Mask{1};
for i=1:size(A{1},1),
    entry(:,:) = Mask{2}(i,:,:);
    A{2}{i} = entry;
end

K = MinimalSetFa(A{1},M);
TM = BM(A,M,K);

eg = eig(TM).';
eM=eig(M).';

dim = size(M,1);

powers=MultiIndices(dim,2*SumRuleOrder-1); 
for i=1:size(powers,1), set1(i) = prod(eM.^-powers(i,:)); end
%
J=zeros(size(A{2}{1})); for i=1:length(A{2}), J=J+A{2}{i}; end
J = J/abs(det(M));
eJ = eig(J).'; 
eJ = DeleteValues([1],eJ);
powers=MultiIndices(dim,SumRuleOrder-1);
for i=1:size(powers,1), ss(i) = prod(eM.^-powers(i,:)); end

set2 = kron(ss,conj(eJ));
set3 = kron(conj(ss),eJ);

set=[set1 set2 set3];
rest = DeleteValues(set,eg);

L2Expon = -dim/2 * log(max(abs(rest)))/log(abs(det(M)));

function Inds = MultiIndices(s,r)
% generate all multi-indices nu of length s such that |nu|=nu_1+...+nu_s <= r
Inds = [];
for i=0:r,
    Inds = [Inds; MultiIndices_r(s,i)];
end

function Inds = MultiIndices_r(s,r)
% generate all multi-indices nu of length s such that |nu|=r
if r==0,
    Inds = zeros(1,s);
elseif s==1,
    Inds = [r];
else
    Inds = [];
    for First=0:r,
        AllButFirst=MultiIndices_r(s-1,r-First);
        Inds=[Inds; [First*ones(size(AllButFirst,1),1) AllButFirst]];
    end
end

% 
% Copyright (c) 2003-5. Thomas P.Y. Yu
%