function [XGrid,YGrid,Zvalue]=SubdivisionPlot(Data, M, Num_iter)
% SubdividePlot -- Subdivision visualization routine
% Usage
%   SubdividePlot(Data, M, k)
% Inputs
%   Data      cell array of 2
%              Data{1} - the support of the subdivision data generated 
%                        after k steps of subdivision
%              Data{2} - subdivision data
%   M         dialation matrix of the subdivision scheme
%   k         number of the iterations
% 
% Output
%   A figure of the Data 
% 
% See Also:  MakeMask1D, MakeMask2D, Subdivide
%

s = size(Data{1},2);
if s == 1,
    X = M^(-Num_iter)*Data{1}(:);
    Y = Data{2}(1:size(Data{1},1));
    plot(X,Y);
elseif s ==2,
    minX = min(Data{1}(:,1))-3; maxX = max(Data{1}(:,1))+3;
    minY = min(Data{1}(:,2))-3; maxY = max(Data{1}(:,2))+3;
    [Alpha1,Alpha2] = meshgrid(minX:maxX,minY:maxY);
    Domain=M^(-Num_iter)*[Alpha1(:)';Alpha2(:)'];
    XGrid=reshape(Domain(1,:),size(Alpha1));
    YGrid=reshape(Domain(2,:),size(Alpha2));

    Zvalue = zeros(size(Alpha1)); Zvalue2 = zeros(size(Alpha1));
    [dontcare,indZ]=intersect([Alpha1(:) Alpha2(:)],Data{1},'rows');
    Zvalue(indZ) = Data{2}(:,1);
    surf(XGrid,YGrid,Zvalue); axis tight,
else 
    error('Sorry, we can not deal with dimension > 2');
end

% 
% Copyright (c) 2003-5. Yonggang Xue and Thomas P.Y. Yu
%