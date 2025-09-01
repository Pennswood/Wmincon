function t = MakeRandomTriSphere(n)
% MakeRandomTriSphere -- make a randomly sampled triangulated sphere 
%  Usage
%    mesh = MakeRandomTriSphere(n)
%  Inputs
%    n       number of vertices 
%  Outputs
%    mesh    mesh{1}: order 0 jet (i.e. vertex position) list
%            mesh{2}: face list
%

t{1} = normr(randn(n,3));
t{2} = convhulln(t{1});

DEBUG=1;
if DEBUG
    if EulerCharacteristic(t)~=2
        error('Not a sphere.')
    end
end

%
% Copyright (c) 2018. Thomas Yu
%
