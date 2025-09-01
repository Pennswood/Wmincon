function sdata = SubdivideEdge_M1Loop(e)
% SubdivideEdge_M1Loop --Implements the Loop scheme for edges in triangular meshes.
%                       This version produces a limit surface with bounded
%                       curvature at extraordinary vertices of valence 3.
%                       Spectrum of valence 3 subdivision matrix:
%                       [1,1/sqrt(8),1/sqrt(8),1/8,1/8,1/8, <1/8...]
%  Usage
%    EdgeVertex=SubdivideEdge_M1Loop(edge)
%  Inputs
%    edge        The edge to be subdivided
%  Outputs
%    sdata       Edge vertex
%
%

global VL FL NL EL EFL

vw=EL(e,1); ve=EL(e,2);
pw = VL(vw,:); pe = VL(ve,:);
[vn,vs] = Corner(vw,ve);
NLv = {};
NLv{1}=NL{vw};
k1=length(NLv{1});
NLv{2}=NL{ve}; 
k2=length(NLv{2});

if (k1~=6)&(k2~=6), k=[k1, k2]; v=[ve , vw]; p=[pw; pe];
elseif ((k1~=6)&(k2==6))|(k1==6&k2==6), k = k1; v = ve; p = pw;
else, k = k2; v = vw; p = pe; 
end

sData={};

for i=1:length(k)
    if k(i)>=6
        lambda = 3/8+cos(2*pi/k(i))/4;
        a = (2*lambda^3)/(k(i)*(1-lambda));
        b = (1/lambda)-3/2;
        beta = lambda*(4+lambda*(5*lambda-8))/(2*(1-lambda));
        M = @(u)a*(1+u).*(b+u).^2;
    elseif k(i)==5
        beta = (31+5*sqrt(5))/64;
        M = @(u)((3+sqrt(5))/32)*((5-sqrt(5))/5+u).^2;
    elseif k(i)==4
        beta = 41/64;
        M = @(u)(1/2)*(1/2+3*u/8).^2;
    else %k==3
        beta = 0.2; % .0762 < beta < 1/3
        g1 = (2*beta+(1-sqrt(8))/24-1/(3*sqrt(8)))/2;
        g2 = g1;
        g0 = g1+1/sqrt(8);
        gammas = [g0,  g1, g2]; % Bounded Curvature
    end
    if k(i)>3, gammas = M(cos(2*pi*(0:1:(k(i)-1))/k(i))); end
    ind = setxor(find(NLv{i}-v(i)),1:k(i));
    NLvi = [NLv{i}(1,ind:k(i)) NLv{i}(1,1:ind-1)];
    sData{i} = (1-sum(gammas))*p(i,:) + gammas*VL(NLvi(:),:);
end
if length(k)==2, sdata = (sData{1}+sData{2})/2; else sdata = sData{1}; end

%Boundary check--not needed for tetrahedron
if vs==0    %Boundary Edge
    sdata = (pw+pe)*(1/2);
end