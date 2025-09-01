function B = BM(a, M, K)
% B = b(M*\alpha-\beta) | \alpha, \beta in K

b = a2bkronProd(a,M);

m = size(a{2}{1}, 1);
len_K = size(K, 1);
ind = 1:len_K^2;
[I,J] = ind2sub([len_K, len_K],ind);
supp = (M*K(I,:)' - K(J,:)')';
index = 1;
B = [];
for i = 1:len_K,
    sub_supp = supp(index:index+len_K-1,:);
    index = index + len_K;
    [C,Ib,Is] = intersect(b{1}, sub_supp, 'rows');
    Is = (Is-1)*m^2+1; Ib = (Ib-1)*m^2+1;
    add_term = repmat(0:m^2-1, length(Is), 1);
    NewIs = repmat(Is, 1, m^2) + add_term; NewIb = repmat(Ib, 1, m^2) + add_term;
    temp = zeros(len_K*m^2, m^2);
    temp(NewIs(:), :) = b{2}(NewIb(:), :);
    B = [B, temp];
end,
