function [K,S] = MinimalSetFa(suppa, M)
% The operator [l(Z^s)]^{rxr} -> [l(Z^s)]^{rxr}
% F_a u(alpha) := \sum_{beta,gamma} a(M alpha - beta) u(beta+gamma) a(gamma)^*
% plays key in role in determining the L2 smoothness of the
% refinement equation/subdivision scheme associated with mask a and
% dilation matrix M. This routines computes the minimal set K such
% that (i)
% [l(K)]^{rxr} is F_a-invariant and (ii)
% contains the eigenvectors of F_a associated with all the nonzero
% eigenvalues of F_a (there are only a finite number of them.)
%
% K only depends on support(a) and M.
%

s = size(suppa,2); % dimension of the domain of the refinable function

% This is an ad-hoc choice as an large enough initial guess
L= 4 * max(max(abs(suppa)));
if s==1,
   K0=(-L:L)';
elseif s==2,
   [X,Y]=meshgrid(-L:L); K0=[X(:), Y(:)];
elseif s==3,
   [X,Y,Z]=ndgrid(-L:L); K0=[X(:), Y(:), Z(:)];
else
   error('Dimension > 3 not supported by this version.');
end

%%%%
S = MinkowskiSum(suppa, -suppa);

invM = inv(M);

counter = 0;
while 1,
    counter = counter + 1;
    % [counter, size(K0,1)], % pause
    
    K = (invM * (MinkowskiSum(S,K0))')';
    % Keep only the lattice points in K
    K = KeepIntegers(K);
    K = unique(K,'rows');
    K = intersect(K,K0,'rows');
    
    if isempty(setxor(K,K0,'rows')), % meaning K = K0
        break,
    else
        K0 = K;
    end
end
%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function C=MinkowskiSum(A,B)
m = size(A,1); n = size(B,1);
C = kron(A,ones(n,1)) + kron(ones(m,1),B);
C = unique(C,'rows');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function S = KeepIntegers(K)
% Keep only the lattice points in temp
fracpart=abs(K-round(K));
I = find(sum(fracpart,2)<=10*eps);
S = round(K(I,:));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%