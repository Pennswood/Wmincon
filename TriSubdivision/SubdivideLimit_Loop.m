function lvert = SubdivideLimit_Loop(v)
% SubdivideLimit_Loop -- Limit position of a vertex given by the Loop scheme
%  Usage
%    lvert = SubdivideLimit_Loop(v)
%  Inputs
%    v           The index of the vertex to be subdivided.
%  Outputs
%    lvert       coordinates of the limit vertex
%  

global VL FL NL

NLv=NL{v};
k=length(NLv);
% Interior = (EFL(NLv(1),NLv(k))>0) & (k>2);
Interior = 1;

if Interior % Not a boundary vertex
    b = 5/4 - (3+2*cos(2*pi/k))^2/32;
    e = 3*k/(4*b);
    lvert = e*VL(v,:)+ (k*VL(v,:)+sum(VL(NLv,:)))/2;
    lvert = lvert/(e+k);
else % A boundary vertex
    lvert = VL(v,:);
    warning('Boundary vertex is unchanged.');
end

% 
% Copyright (c) 2006. Thomas P.Y. Yu
% 