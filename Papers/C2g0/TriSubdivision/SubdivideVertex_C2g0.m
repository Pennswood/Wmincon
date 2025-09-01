function sdata = SubdivideVertex_Zero(v)
% SubdivideVertex_Zero --Implements the vertex rule for triangular mesh wih only valence 3 and 6 vertices and no boundary.
%  Usage
%    EvenControlPoint = SubdivideVertex_Zero(v)
%  Inputs
%    v           The index of the vertex to be subdivided.
%  Outputs
%    sdata       Even vertex
%

global VL FL NL EL EFL

NLv=NL{v};
k=length(NLv);
Interior = (EFL(NLv(1),NLv(k))>0) & (k>2);
if k==3
    s2=295/19264; 
    s3=1403/28896; 
    s1=2101/9632;
end
if Interior % Not a boundary vertex
    if k==6
        beta=3/32;
        center=7/16;
        sdata=center*VL(v,:)+beta*sum(VL(NLv,:));
    elseif k==3
        NL1=[];
        for i=1:k
        NL1=[NL1,NL{NLv(i)}]; %all neighbors of the 3 first rings
        end
        [C1,C2]=Corner(NLv(1),NLv(2));
        NL2=[C1,C2];
        for i=2:k-1
        [C1,C2]=Corner(NLv(i),NLv(i+1));
        NL2=[NL2,C1,C2];
        end
        [C1,C2]=Corner(NLv(k),NLv(1));
        NL2=[NL2,C1,C2]; % all points that are neighbors to 2
        sdata=s2*sum(VL(NL1,:))+(s3-2*s2)*sum(VL(NL2,:))+(s1-2*s2)*sum(VL(NLv,:))+(1-2*k*s3-k*s1)*VL(v,:);
    else
         sdata=VL(v,:);
    end
else % A boundary vertex
    sdata=VL(v,:);
end

% 
% Copyright (c) 2010. Sara Grundel and Thomas Yu
% 