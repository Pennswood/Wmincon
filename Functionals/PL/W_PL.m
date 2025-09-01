function [W,dW] = W_PL(cmesh,scheme)
% W_PL -- Discrete Willmore energy of a PL surface and its gradient w.r.t. 
%         vertex positions
%
%  Usage
%    [W,dW] = W_PL(trimesh,scheme)
% 
%  Inputs
%    trimesh      cell of length 3,
%                 trimesh{1}: vertex list, Vx3 array, V = #vertices
%                 trimesh{2}: face list, Fx3 array, F = # faces
%                 trimesh{3}: neighbor list
%                 trimesh{4}: edge list
%
%    scheme       name of the scheme for discrete Willmore energy, one of
%                 'HKS', 'MDSB', 'Bobenko'
%
%  Outputs
%    W            a discrete Willmore energy of the input PL surface
%    dW           gradient of W
% 
%  See Also:  Precompute_PL
%
%  References
%    Minimizing the squared mean curvature integral for surfaces in space
%    forms, by Lucas Hsu, Rob Kusner, and John Sullivan, Experiment. Math.
%    1992.
%
%    Discrete Differential-Geometry Operators for Triangulated 2-Manifolds,
%    by Mark Meyer, Mathieu Desbrun, Peter Schroder and Alan H. Barr,
%    VisMath 2002.
%
%    Discrete Willmore Flow, by Alexander I. Bobenko and Peter Schroder,
%    Eurographics Symposium on Geometry Processing 2005.
%
eval(['[W,dW] = W_PL_' scheme '(cmesh);']);
end

%
% Copyright (c) 2017 Patrick Brogan, Yilin Yang and Thomas Yu
%