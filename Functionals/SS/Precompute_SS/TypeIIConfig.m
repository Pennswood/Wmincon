function [U, V, ind] = TypeIIConfig(U,V)
% TypeIIConfig -- Preprocess points (U,V) to find the subtriangles they
% belong to and their new coordinates w.r.t. the corresponding subtriangle
%  Usage
%    [U, V, ind] = TypeIConfigLoop(U,V)
%  Inputs
%    U,V           the (U,V) coordinates in the reference triangle, bounded
%                  by (0,0),(1,0),(0,1), column of any size.
%  Outputs
%    U,V           the new (U,V) coordinates w.r.t. the subtriangles they
%                  belong to 
%    ind           subtriangles that (U,V) belong to
%

U = U(:);
V = V(:);
Ref = [0 0; 1 0; 0 1]';
%% find the subtriangle k that each (U,V) belongs to 
if sum(((U+V)>=0) + (U>=0) + (V>=0) + ((U+V)<=1))==4*length(U),
    uvw=Cartesian2Barycentric([U';V'],Ref);
else
    error('(U,V) should be inside the triangle bounded by (0,0),(1,0),(0,1).');
end
u=uvw(1,:); v=uvw(2,:); w=uvw(3,:);
k=2*(u>1/2) + 3*(v>1/2) + 4*(w>1/2) + 1*(((u<=1/2)+ (v<=1/2) + (w<=1/2))==3); k=k(:);

ind = cell(1,4);
for j=1:4, ind{j}=find(k==j);   end

%% compute the new (U,V) coordinates
load Tri2;

for i = 1:4
    [A, b] = AffineX(Tri2{i}, Ref);
    temp = [U(ind{i},:) V(ind{i},:) ones(length(ind{i}),1)] *[A b]';
    U(ind{i},:) = temp(:,1);
    V(ind{i},:) = temp(:,2);
end
        