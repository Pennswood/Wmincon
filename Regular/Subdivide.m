function Fine_Data = Subdivide(Mask,M,Initial_Data,Num_iter)
% Subdivide -- Subdivision routine
% Usage
%   FineData = Subdivide(Mask,M,InitialData,NumIter)
% 
% Inputs
%   mask            cell array of length 2
%                     mask{1} - support of the mask, length(supp) by s matrix, where
%                               s = spatial dimension of the subdivision scheme
%                     mask{2} - mask entries, length(supp) by m by m matrix
%   M               dialation Matrix, s by s matrix
%   InitialData     cell array of length 2
%                     InitialData{1} - support of the initial data, length(supp) by s matrix
%                     InitialData{2} - length(supp) x m  matrix
%   NumIter         number of the iterations
% 
% Outputs
%   FineData        cell array of length 2, same structure as InitialData
%
% Comments
%   A subdivision operator S: [l(Z^s)]^{1xm} -> [l(Z^s)]^{1xm} is defined
%   by S v (alpha) = \sum_beta v(beta) a(alpha - M beta), where a() is the
%   mask of the subdivision operator and is a finitely supported sequence of 
%   mxm matrices, M is the dilation matrix of the scheme and is a s x s 
%   integer matrix with determinant > 1.
% 
% See Also:  MakeMask1D, MakeMask2D, SubdivisionPlot
% 

v = Initial_Data;
A_supp_length = size(Mask{1},1);
m = size(Mask{2},1);

for i = 1:Num_iter
    v_supp_length = size(v{1},1);
    % pile them up
    supp_tmp = []; data_tmp = [];
    for j = 1:A_supp_length,
        supp_tmp = [supp_tmp; (M*v{1}')' + repmat(Mask{1}(j,:),v_supp_length,1)];
        MaskEntry = squeeze(Mask{2}(j,:,:));
        data_tmp = [data_tmp; v{2}*MaskEntry];
    end
    % Extract the distinct indices, and sum up the items 
    % associated to the same index
    [B,I,J] = unique(supp_tmp,'rows');
    v{1} = B;
    Jlength = length(J); 
    SumMatrix = sparse(J',(1:Jlength),ones(1,Jlength),length(B),Jlength);
    v{2} = SumMatrix * data_tmp;
end
Fine_Data = v;

% 
% Copyright (c) 2003-5. Yonggang Xue and Thomas P.Y. Yu
%
