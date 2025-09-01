function b = a2bkronProd(a,M)
% a - subdivision mask, a{1}- mask support,  a{2} - mask matrices attached to a{1}
% M - dialation matrix
% b - b(\alpha) = Sum_\beta a(\beta)^* (**) a(\alpha + \beta) / abs(det(M)),
%     where (**) denotes the Kronecker Product

m = size(a{2}{1}, 1);
n = size(a{1}, 1);
cola = blkdiag(a{2}{:})*repmat(eye(m),n,1);
A = []; d = [];
for i= 1:n, %i %the support length of mask a;
    beta = a{1}(i,:);
    A = [A; a{1} - repmat(beta, n, 1)];
    prod = kron(a{2}{i}, cola)/abs(det(M));
    d = [d; (reshape(permute(reshape(prod', m^2, m, n, m), [1 2 4 3]), m^2, m^2*n))'];
 end,
% size(d)
 
[B,I,J] = unique(A,'rows');
Jlength = length(J);
addterm = repmat((0:m^2-1),Jlength,1);
J = repmat((J-1)*m^2+1,m^2,1) + addterm(:);
indCol = ((1:Jlength)'-1)*m^2 + 1;
indCol = repmat(indCol, m^2, 1) + addterm(:);
SumMatrix = sparse(J',indCol,ones(1,m^2*Jlength),m^2*length(B),m^2*Jlength);

% size(SumMatrix)
res = SumMatrix*d;
b{1} = B; b{2} = res;