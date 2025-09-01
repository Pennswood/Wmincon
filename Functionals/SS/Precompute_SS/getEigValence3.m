function [Lambda, EigV, invEigV] = getEigValence3(N)
%  getEig -–  Get the eigenvalues and eigenvectors of the subdivision
%  matrix given the valence of the extraordinary (first) vertex.
%  Ref: Evaluation of Loop Subdivision Surfaces, Jos stam
%
%  Usage
%    [Lambda, EigV] = getEig(N)
%  Inputs
%    N                   the valence of the extraordinary (first) vertex
%  Outputs
%   Lambda,              eigenvalues, not diagonal
%   EigV                 eigenvectors and generalized eigenvectors
%   invEigV              the inverse of the (generalized) eigenvector
%                        matrix
if N ~= 3
    disp('getEigValence3 only deals with the case valence = 3');
    return;
else
    Lambda = diag([ 1 1/4 1/4 1/8 1/8 1/8 1/16 1/16 1/16]);
    Lambda = Lambda + diag([0 0 0 0 0 0 0 1],1);
    EigV = [[ 1, 1, 1, 1, 1, 1, 1, 1, 1]
        [ 0, 0, 1, -1, -3, 0, 3, 4, 0]
        [ 0, -1, 0,  1,  0, -4, -3, 0, 3]
        [ 0, 0, 0, 0,  1, 1,  0, 0, 0]
        [ 0, 0, 0, 0, -1, 0,  1, 1, 0]
        [ 0, 0, 0, 0,  1, 0, -1, 0, 1]
        [ 0, 0, 0, 0, 0, 1, 0, 0, 0]
        [ 0, 0, 0, 0, 0, 1, 0, 1, 0]
        [ 16/5, -32/15, -32/15, -32/15, 96/5, 0, 96/5, 0, 96/5]]';
    
    invEigV = [[  2/5,    1/5,    1/5,    1/5,  0, 0,  0,  0,  0]
[    0,   -1/3,    2/3,   -1/3,  0, 0,  0,  0,  0]
[    0,   -2/3,    1/3,    1/3,  0, 0,  0,  0,  0]
[   -8,      0,      3,      3,  1, 0,  1,  0,  0]
[   -8,      3,      0,      3,  0, 0,  1,  0,  1]
[   -4,      3,      0,      0,  0, 0,  0,  0,  1]
[    0,     -1,      1,      0, -1, 1,  0, -1,  1]
[ 38/5, -28/15, -43/15, -28/15,  0, 0, -1,  1, -1]
[ 3/16,  -1/16,  -1/16,  -1/16,  0, 0,  0,  0,  0]];
    
end