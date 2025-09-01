function I = BaryIndicies(D)

I=[];
for i=D:-1:0,
    for j=(D-i):-1:0,
        I = [I; [i,j,D-i-j]];
    end,
end

% 
% Copyright (c) 2011. Thomas Yu
% 