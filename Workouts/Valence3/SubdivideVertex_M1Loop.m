function sdata = SubdivideVertex_M1Loop(v)
% SubdivideVertex_M1Loop --Implements the Loop's modified scheme for
% triangular mesh vertices.
%                       Spectrum of valence 3 subdivision matrix:
%                       [1,1/sqrt(8),1/sqrt(8),1/8,1/8,1/8, <1/8...]
%  Usage
%    EvenControlPoint = SubdivideVertex_M1Loop(v)
%  Inputs
%    v           The index of the vertex to be subdivided.
%  Outputs
%    sdata       Even vertex
%
%  
global VL FL NL EL EFL

NLv=NL{v};
k=length(NLv);
if k>=6
    lambda = 3/8+cos(2*pi/k)/4;
    beta = lambda*(4+lambda*(5*lambda-8))/(2*(1-lambda));
    alpha = 1-beta+lambda^2;
elseif k==5
    alpha = (81-5*sqrt(5))/128;
elseif k==4
    alpha = 1/2;
elseif k==3
    beta = 0.2; % 0.0762<beta<1/3 (must be the same as beta in SubdivideEdge). 
    alpha = 1-3*beta;
end
sdata=alpha*VL(v,:)+((1-alpha)/k)*sum(VL(NLv,:));

%Boundary check
Interior = (EFL(NLv(1),NLv(k))>0) & (k>2);
if ~Interior% A boundary vertex
    n1=VL(NLv(1),:);
    n2=VL(NLv(k),:);
    sdata=(3/4)*VL(v,:)+(1/8)*(n1+n2);
end
