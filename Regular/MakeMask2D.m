function [mask,M] = MakeMask2D(Name,Par)
% MakeMask -- build a 2D subdivision mask
% Usage
%   mask = MakeMask(Name[,Par])
% Inputs
%   Name  String. Name of mask; name of family of scheme
%         Examples: 'BSpline', 'Hermite2ID6','Hermite2ID4','Butterfly' ...
%   Par   vecter, parameters for some schemes
%         Examples: Par = 2 for 'BSpline' means the Quadratic B-Spline mask
% Outputs
%   mask  cell of 2
%         mask{1} - the support of the mask, length(supp) by s matrix, where s = dimension
%         mask{2} - the matrix attached to the grid in {1}, length(supp) by m by m matrix
%   M     2x2 matrix, the dilation matrix
% 
% See Also:  MakeMask1D
%

M2 = [1 1; 1 -1]; M3 = [1 -2; 2 -1]; M4 = 2*eye(2);

%Hermite Schemes
if strcmpi(Name, 'Hermite2ID6'),
    syms t1 real, load D62I.mat;
    mask{1} = D62I{1};
    supplength = length(D62I{1}); m = size(D62I{2}(:,:,1),1);
    mask{2} = subs(reshape(D62I{2}, supplength*m, m), t1, Par);
    mask{2} = reshape(mask{2}, m, m, supplength);
    dummymask = {};
    for i=1:supplength, 
        MaskEntry(:,:) = mask{2}(:,:,i); 
        dummymask{1}(i,:,:) = MaskEntry'; 
    end
    mask{2}  = dummymask{1};
    M = M4;
elseif strcmpi(Name, 'Hermite2ID4'),
    syms t1 real, load D42I.mat;
    mask{1} = D42I{1};
    supplength = length(D42I{1});% == 9 
    m = size(D42I{2}(:,:,1),1); % == 3
    mask{2} = subs(reshape(D42I{2}, supplength*m, m), t1, Par);
    mask{2} = reshape(mask{2}, m, m, supplength);
    dummymask = {};
    for i=1:supplength, MaskEntry(:,:) = mask{2}(:,:,i); dummymask{1}(i,:,:) = MaskEntry'; end
    mask{2}  = dummymask{1};
    M=M4;
elseif strcmpi(Name, 'HD2_DHMM'),
    L11 = -11/32; % Proposition 7 of DHMM's paper
    L = [1/2 -1/8; 1-2*L11 L11]; 
    k02 = 5/256; k12 = 1/16; k22 = -13/32;
    K = [1/2  -2*k02-1/8 k02; 3/2+12*k12 -6*k12-1/4 k12; 0 1-2*k22 k22];
    D = diag([1 1/2 1/2 1/4 1/4 1/4]); 
    mask{1} = [0 0; -1 -1; 1 -1; 1 1; -1 1; -1 0; 0 -1; 1 0; 0 1];
    %
    mask{2}(1,:,:) = D; % A(0,0)
    %
    B = [K(1,1) K(1,2) 0 K(1,3) 0 0; K(2,1) K(2,2) 0 K(2,3) 0 0; ...
            0 0 L(1,1) 0 L(1,2) 0; K(3,1) K(3,2) 0 K(3,3) 0 0; ...
            0 0 L(2,1) 0 L(2,2) 0; 0 0 0 0 0 1/2];
    e=-1; S = diag([1,e,1,1,e,1]); mask{2}(8,:,:) = D*S*B*S; % A(1,0)
    e=1; S = diag([1,e,1,1,e,1]); mask{2}(6,:,:) = D*S*B*S; % A(-1,0)
    %
    B = [K(1,1) 0 K(1,2) 0 0 K(1,3); 0 L(1,1) 0 0 L(1,2) 0; ...
            K(2,1) 0 K(2,2) 0 0 K(2,3); 0 0 0 1/2 0 0; ...
            0 L(2,1) 0 0 L(2,2) 0; K(3,1) 0 K(3,2) 0 0 K(3,3)];
    e=-1; S = diag([1 1 e 1 e 1]); mask{2}(9,:,:)=D*S*B*S; % A(0,1)
    e=1; S = diag([1 1 e 1 e 1]); mask{2}(7,:,:)=D*S*B*S; % A(0,-1)
    %
    B = [K(1,1) K(1,2) K(1,2) K(1,3) 2*K(1,3) K(1,3); ...
            K(2,1) K(2,2) K(2,2) K(2,3) 2*K(2,3) K(2,3); ...
            K(2,1) K(2,2) K(2,2) K(2,3) 2*K(2,3) K(2,3); ...
            K(3,1) K(3,2)+L(2,1) K(3,2)-L(2,1) K(3,3)+L(2,2) 2*K(3,3) K(3,3)-L(2,2); ...
            K(3,1) K(3,2) K(3,2) K(3,3) 2*K(3,3) K(3,3); ...
            K(3,1) K(3,2)-L(2,1) K(3,2)+L(2,1) K(3,3)-L(2,2) 2*K(3,3) K(3,3)+L(2,2)];
    R = diag([1/2 1/2 1/2 1/4 1/4 1/4]);
    e1=-1; e2=-1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(4,:,:)=D*R*S*B*S; % A(1,1)
    e1=-1; e2=1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(3,:,:)=D*R*S*B*S; % A(1,-1)
    e1=1; e2=1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(2,:,:)=D*R*S*B*S; % A(-1,-1)
    e1=1; e2=-1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(5,:,:)=D*R*S*B*S; % A(-1,1)
    %
    for i=1:9, MaskEntry(:,:)=mask{2}(i,:,:); mask{2}(i,:,:) = MaskEntry'; end
    M=M4;   
elseif strcmpi(Name, 'HR2_DHMM'),
    L11 = -15/64; 
    k02 = 1/64; k12 = 1/64; k22 = -15/64; % Proposition 6 of DHMM's paper
    L = [1/2 -1/8; 1-2*L11 L11]; 
    K = [1/2  -2*k02-1/8 k02; 3/2+12*k12 -6*k12-1/4 k12; 0 1-2*k22 k22]; %Equation (24) of DHMM's paper
    D = diag([1 1/2 1/2 1/4 1/4 1/4]); 
    mask{1} = [0 0; -1 -1; 1 -1; 1 1; -1 1; -1 0; 0 -1; 1 0; 0 1];
    %
    mask{2}(1,:,:) = D; % A(0,0)
    %
    B = [K(1,1) K(1,2) 0 K(1,3) 0 0; K(2,1) K(2,2) 0 K(2,3) 0 0; ...
            0 0 L(1,1) 0 L(1,2) 0; K(3,1) K(3,2) 0 K(3,3) 0 0; ...
            0 0 L(2,1) 0 L(2,2) 0; 0 0 0 0 0 1/2];
    e=-1; S = diag([1,e,1,1,e,1]); mask{2}(8,:,:) = D*S*B*S; % A(1,0)
    e=1; S = diag([1,e,1,1,e,1]); mask{2}(6,:,:) = D*S*B*S; % A(-1,0)
    %
    B = [K(1,1) 0 K(1,2) 0 0 K(1,3); 0 L(1,1) 0 0 L(1,2) 0; ...
            K(2,1) 0 K(2,2) 0 0 K(2,3); 0 0 0 1/2 0 0; ...
            0 L(2,1) 0 0 L(2,2) 0; K(3,1) 0 K(3,2) 0 0 K(3,3)];
    e=-1; S = diag([1 1 e 1 e 1]); mask{2}(9,:,:)=D*S*B*S; % A(0,1)
    e=1; S = diag([1 1 e 1 e 1]); mask{2}(7,:,:)=D*S*B*S; % A(0,-1)
    %
    B = [2*K(1,1)^2 K(1,2)*(L(1,1)+K(1,1)) K(1,2)*(L(1,1)+K(1,1)) K(1,3)*(K(1,1)+1/2) 2*K(1,2)*L(1,2) K(1,3)*(K(1,1)+1/2); ...
            K(2,1)*K(1,1) K(2,2)*L(1,1) K(2,1)*K(1,2) K(2,3)/2 K(2,2)*L(1,2) K(2,1)*K(1,3); ...
            K(2,1)*K(1,1) K(2,1)*K(1,2) K(2,2)*L(1,1) K(2,1)*K(1,3) K(2,2)*L(1,2) K(2,3)/2; ...
            K(3,1)*K(1,1) L(2,1)*(L(2,2)+K(2,2)) L(2,1)*(L(2,2)+K(2,2)) L(2,1)*K(2,3) 2*L(2,2)^2 L(2,1)*K(2,3); ...
            2*L(2,1)*K(2,1) K(3,2) K(3,2) K(3,3) 2*K(3,3) K(3,3); ...
            K(3,1)*K(1,1) K(3,1)*K(1,2) K(3,2)*L(1,1) K(3,1)*K(1,3) K(3,2)*L(1,2) K(3,3)/2];
    R = diag([1/2 1 1 1 1/2 1]);
    e1=-1; e2=-1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(4,:,:)=D*R*S*B*S; % A(1,1)
    e1=-1; e2=1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(3,:,:)=D*R*S*B*S; % A(1,-1)
    e1=1; e2=1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(2,:,:)=D*R*S*B*S; % A(-1,-1)
    e1=1; e2=-1; S=diag([1 e1 e2 1 e1*e2 1]); mask{2}(5,:,:)=D*R*S*B*S; % A(-1,1)
    %
    for i=1:9, MaskEntry(:,:)=mask{2}(i,:,:); mask{2}(i,:,:) = MaskEntry'; end
    %
    M=M4;   
elseif strcmpi(Name, 'HermiteQuincunxD4'),
    load D4Quincunx.mat;
    mask{1} = D4Quincunx{1};
    supplength = length(D4Quincunx{1}); m = size(D4Quincunx{2}(:,:,1),1);
    mask{2} = double(reshape(D4Quincunx{2}, supplength*m, m));
    mask{2} = reshape(mask{2}, m, m, supplength);
    dummymask = {};
    for i=1:supplength, MaskEntry(:,:) = mask{2}(:,:,i); dummymask{1}(i,:,:) = MaskEntry'; end
    mask{2}  = dummymask{1};
    clear dummymask
    M=M2;
elseif strcmpi(Name, 'HermiteSqrt3D6'),
    syms t1 real,
    load D6Sqrt3.mat;
    mask{1} = D6Sqrt3{1};
    supplength = length(D6Sqrt3{1}); m = size(D6Sqrt3{2}(:,:,1),1);
    mask{2} = subs(reshape(D6Sqrt3{2}, supplength*m, m),t1,Par);
    mask{2} = reshape(mask{2}, m, m, supplength);
    dummymask = {};
    for i=1:supplength, 
        MaskEntry(:,:) = mask{2}(:,:,i); 
        dummymask{1}(i,:,:) = MaskEntry'; 
    end
    mask{2}  = dummymask{1};
    clear dummymask
    M=M3;
elseif strcmpi(Name, 'HermiteButterfly'),
    syms t1 real,
    load HermiteButterfly.mat;
    mask{1} = HermiteButterfly{1};
    supplength = length(HermiteButterfly{1}); m = size(HermiteButterfly{2}(:,:,1),1);
    mask{2} = subs(reshape(HermiteButterfly{2}, supplength*m, m),t1,Par);
    mask{2} = reshape(mask{2}, m, m, supplength);
    dummymask = {};
    for i=1:supplength, MaskEntry(:,:) = mask{2}(:,:,i); dummymask{1}(i,:,:) = MaskEntry'; end
    mask{2}  = dummymask{1};
    clear dummymask
    M=M4;
    %Scalar Schemes
elseif strcmpi(Name, 'BSpline'),
    n = Par;
    for i= 1:n+2, mask1D(i) = nchoosek(n+1,i-1)/pow2(n); end,
    mat = mask1D'*mask1D;
    tmp = repmat(0:n+1, n+2,1);     mask{1}(:,1) = tmp(:);
    tmp = flipud(tmp');    mask{1}(:,2) = tmp(:);
    mask{2} = reshape(mat(:),1,1,(n+2)^2);
    dummymask = {};
    for i=1:(n+2)^2, 
        MaskEntry(:,:) = mask{2}(:,:,i); 
        dummymask{1}(i,:,:) = MaskEntry'; 
    end
    mask{2}  = dummymask{1};
    clear dummymask
    M=M4;
elseif strcmpi(Name, 'Scalar2ID6'),
    mask{1} = [0 0; -1 -1; 0 -1; 1 0; 1 1; 0 1; -1 0];
    mask{2} = [1;.5;.5;.5;.5;.5;.5];
    mask{2} = reshape(mask{2},7,1,1);
    M=M4;
elseif strcmpi(Name, 'Scalar2ID4'),
    mask{1} = [0 0; -1 -1; 1 -1; 1 1; -1 1; -1 0; 0 -1; 1 0; 0 1];
    mask{2} = [1;1/4;1/4;1/4;1/4;1/2;1/2;1/2;1/2];
    mask{2} = reshape(mask{2},9,1,1);
    M=M4;
elseif strcmpi(Name, 'ScalarQuincunxD4'),
    mask{1} = [0 0; -1 0; 0 -1; 1 0; 0 1];
    mask{2} = [1;1/4;1/4;1/4;1/4];
    mask{2} = reshape(mask{2},5,1,1);
    M=M2;
elseif strcmpi(Name, 'ScalarSqrt3D6'),
    mask{1} = [0 0; -1 -1; 0 -1; 1 0; 1 1; 0 1; -1 0];
    mask{2} = [1;1/3;1/3;1/3;1/3;1/3;1/3];
    mask{2} = reshape(mask{2},7,1,1);
    M=M3;
elseif strcmpi(Name, 'Butterfly'),
    w = Par;
    mask{1} = [0 0;1 0;-1 0;1 2;-1 -2;-1 2;3 2;1 -2;-3 -2;0 1;0 -1;2 1;...
            -2 -1;2 -1;-2 1;2 3;-2 -3;1 1;-1 -1;1 -1;-1 1;1 3;3 1;-1 -3;-3 -1];
    mask{2}(1,:,:) = 1;  mask{2}(2,:,:) = 1/2;  mask{2}(3,:,:) = 1/2;  mask{2}(4,:,:) = 2*w;
    mask{2}(5,:,:) = 2*w;  mask{2}(6,:,:) = -w;  mask{2}(7,:,:) = -w;  mask{2}(8,:,:) = -w;
    mask{2}(9,:,:) = -w;  mask{2}(10,:,:) = 1/2;  mask{2}(11,:,:) = 1/2; mask{2}(12,:,:) = 2*w;
    mask{2}(13,:,:) = 2*w;  mask{2}(14,:,:) = -w;  mask{2}(15,:,:) = -w;  mask{2}(16,:,:) = -w;
    mask{2}(17,:,:) = -w;  mask{2}(18,:,:) = 1/2;  mask{2}(19,:,:) = 1/2;  mask{2}(20,:,:) = 2*w;
    mask{2}(21,:,:) = 2*w; mask{2}(22,:,:) = -w;  mask{2}(23,:,:) = -w;  mask{2}(24,:,:) = -w;
    mask{2}(25,:,:) = -w;
    M=M4;
elseif strcmp(Name, '3DirBoxSpline') | strcmp(Name, 'Loop'),
    mask{1}=[0 0; 2 0; 2 2; 0 2; -2 0; -2 -2; 0 -2; ...
            1 1; -1 -1; 1 0; -1 0; 0 1; 0 -1; ...
            1 -1; -1 1; 1 2; -1 -2; 2 1; -2 -1];
    mask{2}=[5/8; 1/16; 1/16; 1/16; 1/16; 1/16; 1/16;...
            3/8; 3/8; 3/8; 3/8; 3/8; 3/8; ...
            1/8; 1/8; 1/8; 1/8; 1/8; 1/8];
    mask{2}=reshape(mask{2},length(mask{2}),1,1);
    M=M4;
elseif strcmp(Name, '4DirBoxSplineDouble'),
    % Box Spline defined by the 4 directions [1,0], [0,1], [1,1], [1,-1], each with multiplicity 2
    mask{1} = [0 0; 1 0; 1 1; 0 1; -1 1; -1 0; -1 -1; 0 -1; 1 -1];
    mask{2}(1,:,:) = 4/8; mask{2}(2,:,:) = 2/8; mask{2}(3,:,:) = 1/8;
    mask{2}(4,:,:) = 2/8; mask{2}(5,:,:) = 1/8; mask{2}(6,:,:) = 2/8;
    mask{2}(7,:,:) = 1/8; mask{2}(8,:,:) = 2/8; mask{2}(9,:,:) = 1/8;
    M=M2;
elseif strcmp(Name, 'ZwartPowell'),
    % Box Spline defined by the 4 directions [1,0], [0,1], [1,1], [1,-1], each with multiplicity 1
    mask{1} = [0 0; 0 -1; 1 0; 1 -1];
    mask{2}=[1/2 1/2 1/2 1/2];
    mask{2}=reshape(mask{2},length(mask{2}),1,1);
    M=M2;
elseif strcmp(Name, 'DualHermite2ID4'),
    mask{1} = [-1,0; -1 1; ...
            0,-1; 0,0; 0 1; 0 2; ...
            1,-1; 1,0; 1 1; 1 2; ...
            2,0; 2 1];
    mask{2}(1,:,:) = [0.2188    0.4375    0.1875; -0.0469   -0.0938   -0.0938; -0.0313   -0.0625    0.0625];
    mask{2}(2,:,:) = [0.2188    0.4375   -0.1875; -0.0469   -0.0938    0.0938; 0.0313    0.0625    0.0625];
    mask{2}(3,:,:) = [0.2188    0.1875    0.4375; -0.0313    0.0625   -0.0625; -0.0469   -0.0938   -0.0938];
    mask{2}(4,:,:) = [0.5625    0.2500    0.2500; -0.0469    0.0938    0.0313; -0.0469    0.0313    0.0938];
    mask{2}(5,:,:) = [0.5625    0.2500   -0.2500; -0.0469    0.0938   -0.0313; 0.0469   -0.0313    0.0938];
    mask{2}(6,:,:) = [0.2188    0.1875   -0.4375; -0.0313    0.0625    0.0625; 0.0469    0.0938   -0.0938];
    mask{2}(7,:,:) = [0.2188   -0.1875    0.4375; 0.0313    0.0625    0.0625; -0.0469    0.0938   -0.0938];
    mask{2}(8,:,:) = [0.5625   -0.2500    0.2500; 0.0469    0.0938   -0.0313; -0.0469   -0.0313    0.0938];
    mask{2}(9,:,:) = [0.5625   -0.2500   -0.2500; 0.0469    0.0938    0.0313; 0.0469    0.0313    0.0938];
    mask{2}(10,:,:) = [0.2188   -0.1875   -0.4375; 0.0313    0.0625   -0.0625; 0.0469   -0.0938   -0.0938];
    mask{2}(11,:,:) = [0.2188   -0.4375    0.1875; 0.0469   -0.0938    0.0938; -0.0313    0.0625    0.0625];
    mask{2}(12,:,:) = [0.2188   -0.4375   -0.1875; 0.0469   -0.0938   -0.0938; 0.0313   -0.0625    0.0625];
    M = M2;
else 
    error('No such Scheme');
end

% 
% Copyright (c) 2003-5. Thomas P.Y. Yu and Matthew Ferrara and Yonggang Xue
%