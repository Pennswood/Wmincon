function [mask,M] = MakeMask1D(Name,Par)
% MakeMask -- Build a 1D subdivision mask
% Usage
%   mask = MakeMask(Name[,Par])
% Inputs
%   Name  String. Name of mask; name of family of scheme
%         Examples: 'BSpline', '4point', '2point', ...
%   Par   Scalar, parameter for some schemes
%         Examples: Par = 2 for 'BSpline' means the Quadratic B-Spline mask
% Outputs
%   mask  cell of 2
%         mask{1} - the support of the mask, length(supp) column vector
%         mask{2} - the matrix attached to the support specified by mask{1}, a
%                   length(supp) by m by m matrix
%   M     the dilation factor
% 
% See Also:  MakeMask2D
% 

if strcmpi(Name, '2Point'),
    mask{1} = [-1; 0; 1];
    mask{2} = reshape([1/2, 1, 1/2],3,1,1);
    M = 2;
elseif strcmpi(Name, '4Point'),
    w = Par;
    mask{1} = [-3; -2; -1; 0; 1; 2; 3];
    mask{2} = reshape([-w, 0, 1/2+w, 1, 1/2+w, 0, -w],7,1,1);
    M = 2;
elseif strcmpi(Name, 'Bspline'),
    degree = Par;
    for i= 0:degree+1, mask{2}(i+1) = nchoosek(degree+1,i); end,
    mask{2} = reshape(mask{2}/pow2(degree),degree+2,1,1);
    mask{1} = (0:degree+1)';
    M = 2;
elseif strcmpi(Name, 'Bspline_Centered'),
    degree = Par;
    for i= 0:degree+1, mask{2}(i+1) = nchoosek(degree+1,i); end,
    mask{2} = reshape(mask{2}/pow2(degree),degree+2,1,1);
    mask{1} = (0:degree+1)'-floor((degree+1)/2);
    M = 2;
elseif strcmpi(Name, '2PointHermite'),
    mask{1} = [-1; 0; 1];    mask{2}(1,:,:) = [1/2, -1/8; 1/2-2*Par, Par]; 
    mask{2}(2,:,:) = [1 0;0 1/2]; mask{2}(3,:,:) = [1/2, 1/8; 2*Par-1/2, Par];
    M = 2;
elseif strcmpi(Name, '4PointHermite'),
    mask{1} = [-3; -2; -1; 0; 1; 2; 3]; mask{2}(1,:,:) = [13,-3;5,-1]/512;
    mask{2}(3,:,:) = [243,-81;405,-81]/512; mask{2}(5,:,:) = [243,81;-405,-81]/512;
    mask{2}(7,:,:) = [13,3;-5,-1]/512; mask{2}(4,:,:) = [1,0;0,1/2];
    mask{2}(2,:,:) = zeros(2,2); mask{2}(6,:,:) = zeros(2,2);
    M = 2;
else 
    error('Not a valid Scheme name');
end

% 
% Copyright (c) 2003-5. Thomas P.Y. Yu and Matthew Ferrara and Yonggang Xue
%