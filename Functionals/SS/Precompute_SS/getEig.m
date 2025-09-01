function [Lambda, EigV, invEigV] = getEig(N)
%  getEig -–  Get the eigenvalues, eigenvectors and its inverse of the 
%             subdivision matrix A given the valence of the extraordinary 
%             (first) vertex.
%  Ref: Evaluation of Loop Subdivision Surfaces, Jos stam
%       http://www.cs.cmu.edu/afs/cs/user/glmiller/public/computational-geometry/15-852-F10/RelatedWork/Loop-by-Stam.pdf
%
%  We follow the notation in Jos Stam's paper:  
%  A is the subdivision matrix of the one ring data around a type I
%  triangle. 
% 
%   A = [S 0; S11 S12]
%     = EigV * diag(sigma, delta) * EigV^(-1),
%   where EigV = [U0 0; U1 W1],
%         EigV^(-1) = [U0^(-1) 0; -W1^(-1)*U1*U0^(-1) W1^(-1)].
%
%
%  Usage
%    [Lambda, EigV] = getEig(N);
%  Inputs
%    N                   the valence of the extraordinary (first) vertex
%  Outputs
%   Lambda,              eigenvalues, diagonal matrix when N~=3
%   EigV                 eigenvectors
%

if N ~= 3
    sigma = zeros(1,N+1);
    
    % the weight in the extraordinary vertex rule
    if N ==6
        alpha = 1/16;
    else
        % warren
%         alpha = 3/16/N;
        % original loop scheme
        alpha = (1/N)*((5/8)-((3/8)+((1/4)*cos(2*pi/N)))^2);
    end 
    %% eigenvalues and eigenvetors of the lower right block S12
    delta = [1/8, 1/8, 1/8, 1/16, 1/16];
    W1 = [[ 1, 0, 0, 0, 0]
        [ 1, 1, 0, 1, 0]
        [ 0, 1, 0, 0, 0]
        [ 0, 1, 1, 0, 1]
        [ 0, 0, 1, 0, 0]];    
    invW1 = [[  1, 0,  0, 0,  0]
        [  0, 0,  1, 0,  0]
        [  0, 0,  0, 0,  1]
        [ -1, 1, -1, 0,  0]
        [  0, 0, -1, 1, -1]];
    
    %% calculate the REAL eigenvalues and eigenvectors of the upper left block S
    clear i;
    w = exp(2*pi*i/N); %k-th root
    % discret Fourier transform, F is also the eigenvector matrix of the
    % circulant submatrix of S
    F = w.^([0:N-1]'*[0:N-1]);     
    realF = real(F);
    imagF = imag(F);
    
    % F is complex, so we should get the real eigenvetors instead    
    % Notice: In Jos Stam's paper, he grouped the repeated 
    % eigenvalues together. Here we take the order of eigenvalues specified 
    % by the eigenvectors F. It's easier to define the eigenvectors and its 
    % inverse this way.
    RealF = [realF(:,1:floor(N/2)+1) imagF(:,floor(N/2)+2:N)];
    invRealF = zeros(N,N);
    invRealF(1,:) = 1/N*ones(1,N);
    invRealF(2:end,:) = 2/N*(RealF(:,2:end))';
    if mod(N,2) == 0
        invRealF(N/2+1,:) = 1/2*invRealF(N/2+1,:);
    end  
    
    % the eigenvetor matrix of S is U0 = V1*V2
    V1 = [ones(N+1,1) [zeros(1,N); RealF]];
    invV1 = [[1; -1;zeros(N-1,1)] [zeros(1,N); invRealF]];    
    V2 = eye(N+1,N+1);
    V2(1,2) = -8/3*N*alpha;
    V2(2,2) = 1 + 8/3*N*alpha;
    invV2 = eye(N+1,N+1);
    invV2(1,2) = 8/3*N*alpha/(1+8/3*N*alpha);
    invV2(2,2) = 1/(1+8/3*N*alpha);
    
    % define the eigenvalues, eigenvectors and its inverse of S
    sigma(1) = 1;
    sigma(2) = 5/8 - N*alpha;
    sigma(3:end) = 3/8 + 1/4*cos(2*pi/N*[1:(N-1)]);
    U0 = V1*V2;
    invU0 = invV2*invV1;     
    
    %% extend the eigenvectors of S to eigenvectors of A
    % my ordering is different from Jos Stam's, so S11 and S12
    % are slightly different. The eigen info is still the same
    
    % nonzero columns of the lower left block S11
    S11 = [[  1/8,  3/8,    0,    0,  3/8]
        [ 1/16,  5/8, 1/16,    0, 1/16]
        [  1/8,  3/8,  3/8,    0,    0]
        [ 1/16, 1/16,  5/8, 1/16,    0]
        [  1/8,    0,  3/8,  3/8,    0]];
    
    % lower right block S12
    S12 = [[  1/8,    0,    0,    0,    0]
        [ 1/16, 1/16, 1/16,    0,    0]
        [    0,    0,  1/8,    0,    0]
        [    0,    0, 1/16, 1/16, 1/16]
        [    0,    0,    0,    0,  1/8]];
    
    % use equation(4) in Jos Stam's paper to get the extension of the 
    % eigenvectors of S
    U1 = zeros(5,N+1);
    for j = 1:N+1       
        if sigma(j) ~= 1/8
        U1(:,j) = (sigma(j)*eye(5) - S12) \ S11 *U0([1 2 3 4 N+1],j);
        else
            % separate definition for the degenerated case 
            U1(:,j) = [0 8 0 -8 0]';
        end
    end
    
    %% put the eigen-infomation of A together
    EigV = [U0, zeros(N+1,5); U1, W1];
    Lambda = [sigma, delta];
    Lambda = diag(Lambda);
    invEigV = [invU0 zeros(N+1,5); -invW1*U1*invU0 invW1];
else
    % valence = 3
    [Lambda, EigV, invEigV] = getEigValence3(N);
end