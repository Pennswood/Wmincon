function B=DeleteValues(A,B)
% Delete values in A from B.

for i=1:length(A),
   [m,I] = min(abs(B-A(i)));
   B(I) = []; % simply remove the best match
   if m>(10^(-10)), m, disp('Bad match'), end
end
