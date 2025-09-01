function Inds = MultiIndices(s,r)
% generate all multi-indices nu of length s such that |nu|=nu_1+...+nu_s <= r
Inds = [];
for i=0:r,
    Inds = [Inds; MultiIndices_r(s,i)];
end

function Inds = MultiIndices_r(s,r)
% generate all multi-indices nu of length s such that |nu|=r
if r==0,
    Inds = zeros(1,s);
elseif s==1,
    Inds = [r];
else
    Inds = [];
    for First=0:r,
        AllButFirst=MultiIndices_r(s-1,r-First);
        Inds=[Inds; [First*ones(size(AllButFirst,1),1) AllButFirst]];
    end
end

% 
% Copyright (c) 2003-5. Thomas P.Y. Yu
%