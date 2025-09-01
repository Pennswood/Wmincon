function sdata = SubdivideVertex_Loop(v)
% SubdivideVertex_Loop --Implements the loop scheme for triangular mesh vertices.
%  Usage
%    EvenControlPoint = SubdivideVertex_Loop(v)
%  Inputs
%    v           The index of the vertex to be subdivided.
%  Outputs
%    sdata       Even vertex
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.3 (p. 65-68)
%                Masks given in Part (b) of Figure 3.14 (p. 66).
%  

global VL FL NL EL EFL

NLv=NL{v};
k=length(NLv); 
Interior = (k>2) & (EFL(NLv(1),NLv(k))>0 | EFL(NLv(k),NLv(1))>0);

if Interior % Not a boundary vertex
    if k==6
        beta=1/16;
        center=5/8;
    else
        beta=(1/k)*((5/8)-((3/8)+((1/4)*cos(2*pi/k)))^2); % original Loop scheme
        % beta=3/(8*k); % from Warren
        center=1-(k*beta);
    end
    sdata=center*VL(v,:)+beta*sum(VL(NLv,:));
else % A boundary vertex
    n1=VL(NLv(1),:);
    n2=VL(NLv(k),:);
    sdata=(3/4)*VL(v,:)+(1/8)*(n1+n2);
end

% % Warren's scheme
% if Interior % Not a boundary vertex
%     if k==6
%         beta=1/16;
%         center=5/8;
%     elseif k==3
%         beta=3/16; % from Warren
%         center=1-(k*beta);
%     else
%         beta=3/(8*k); % from Warren
%         center=1-(k*beta);
%     end
%     sdata=center*VL(v,:)+beta*sum(VL(NLv,:));
% else % A boundary vertex
%     n1=VL(NLv(1),:);
%     n2=VL(NLv(k),:);
%     sdata=(3/4)*VL(v,:)+(1/8)*(n1+n2);
% end

% 
% Copyright (c) 2005. Matthew Ferrara and Kyle McDonald
% 