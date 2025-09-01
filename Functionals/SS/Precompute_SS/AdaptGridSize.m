function [GridSize_all_levels, W_all_levels] = AdaptGridSize(cmesh, face, scheme, error)
% AdaptGridSize -- Generate the grid size and W at each level of an
% irregular face
%
%  Inputs
%    cmesh         coarse control mesh
%    face          index of a triangular face
%    scheme        'Loop', or 'C2g0'
%    error         the relative error of W
%  Outputs
%    Gridsizes_all_levels  grid size at each level
%    W_all_Levels          W at each level
%

% calculate decay rate of W
ratio = WillmoreRatio(cmesh, face);
% calculate the highest level 
level = ceil(log(error/10)/log(ratio));

%% calculate the accurate W
[~, W_all_levels_accurate] = WillmoreAdaptive_accurate(cmesh, face, scheme, level, error/10);
W_accurate = sum(W_all_levels_accurate);

%% calculate the smallest grid sizes and level that give a W close to W_accurate
load Tri2
GridSize_all_levels = zeros(level+1,1);
W_all_levels = zeros(level+2,1);
W_total = 0;
for i = 0:level
    N = 1;
    W0 = WillmoreAtOneLevel(cmesh, face, scheme, N, i);
    W1 = W_all_levels_accurate(i+1);
    while (abs(W1-W0)/W_accurate)>(error/level)
            N = N+1;
            W0 = WillmoreAtOneLevel(cmesh, face, scheme, N, i);
    end
    if N>1
        N = N-1;
    else
        N = 1;
    end
    GridSize_all_levels(i+1) = N;
    W_level = WillmoreAtOneLevel(cmesh, face, scheme, N, i);
    W_all_levels(i+1) = W_level;
    W_total = W_total + W_level;    
    if(abs(W_level/W_accurate))<(error/level)
        break;
    end
end

level = i;
GridSize_all_levels = GridSize_all_levels(1:level+1);
W_all_levels = W_all_levels(1:level+1);

function ratio = WillmoreRatio(cmesh, face)
% find the valence of the first vertex
v1 = cmesh{2}(face,1);
valence = length(cmesh{3}{v1});
% calculate the decay rate of W
M = FormTriSubdivisionMatrix('Loop', valence, 2); 
E = sort(eig(M),'descend')'; 
ratio = (E(4)/E(3))^2;
