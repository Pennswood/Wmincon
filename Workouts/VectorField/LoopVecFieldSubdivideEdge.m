function  sdata = LoopVecFieldSubdivideEdge(e)

% sdata{1}   --   coordinates of new vertex, 1-by-3 vector
% sdata{2}   --   tangent vector at new vertex, 1-by-2 vector

global VL FL NL EL EFL VecFieldL

vw=EL(e,1);
ve=EL(e,2);
[vn,vs] = Corner(vw,ve);

pw = VL(vw,:);
pe = VL(ve,:);
pn = VL(vn,:);
ps = VL(vs,:); 
sdata{1} = (pw+pe)*(3/8) + (pn+ps)*(1/8);

NLve = NL{ve}; 
n = length(NLve);
theta = 2*pi/n;
i = find(NLve==vw);
if ((i<n & NLve(i+1)==vn) | (i==n & NLve(1)==vn))% NLve is clockwise ordered
    vecfieldve = VecFieldL(ve,1)*[cos(pi+(i-1)*theta) sin(pi+(i-1)*theta)]+VecFieldL(ve,2)*[cos(pi+(i-2)*theta) sin(pi+(i-2)*theta)];
else    % NLve is anti-clockwise ordered
    vecfieldve = VecFieldL(ve,1)*[cos(pi-(i-1)*theta) sin(pi-(i-1)*theta)]+VecFieldL(ve,2)*[cos(pi-(i-2)*theta) sin(pi-(i-2)*theta)];
end

NLvw = NL{vw};
n = length(NLvw);
theta = 2*pi/n;
i = find(NLvw==ve);
if ((i<n & NLvw(i+1)==vs) | (i==n & NLvw(1)==vs))  % NLvw is clockwise ordered
    vecfieldvw = VecFieldL(vw,1)*[cos((i-1)*theta) sin((i-1)*theta)] + VecFieldL(vw,2)*[cos((i-2)*theta) sin((i-2)*theta)];
else  % anti-clock
    vecfieldvw = VecFieldL(vw,1)*[cos(-(i-1)*theta) sin(-(i-1)*theta)] + VecFieldL(vw,2)*[cos(-(i-2)*theta) sin(-(i-2)*theta)];
end

NLvn = NL{vn};
n = length(NLvn);
theta = 2*pi/n;
i = find(NLvn==ve);
if ((i<n & NLvn(i+1)==vw) | (i==n & NLvn(1)==vw)) % clockwise
    vecfieldvn = VecFieldL(vn,1)*[cos(3*pi/2+theta/2+(i-1)*theta) sin(3*pi/2+theta/2+(i-1)*theta)] + VecFieldL(vn,2)*[cos(3*pi/2+theta/2+(i-2)*theta) sin(3*pi/2+theta/2+(i-2)*theta)];
else  % anti-clockwise
     vecfieldvn = VecFieldL(vn,1)*[cos(3*pi/2+theta/2-(i-1)*theta) sin(3*pi/2+theta/2-(i-1)*theta)] + VecFieldL(vn,2)*[cos(3*pi/2+theta/2-(i-2)*theta) sin(3*pi/2+theta/2-(i-2)*theta)];
end
 
 NLvs = NL{vs};
 n = length(NLvs);
 theta = 2*pi/n;
 i = find(NLvs==vw);
 if ((i<n & NLvs(i+1)==ve) | (i==n & NLvs(1)==ve))% clockwise
     vecfieldvs = VecFieldL(vs,1)*[cos(pi/2+theta/2+(i-1)*theta) sin(pi/2+theta/2+(i-1)*theta)] + VecFieldL(vs,2)*[cos(pi/2+theta/2+(i-2)*theta) sin(pi/2+theta/2+(i-2)*theta)];
 else % anti-clockwise
     vecfieldvs = VecFieldL(vs,1)*[cos(pi/2+theta/2-(i-1)*theta) sin(pi/2+theta/2-(i-1)*theta)] + VecFieldL(vs,2)*[cos(pi/2+theta/2-(i-2)*theta) sin(pi/2+theta/2-(i-2)*theta)];
 end
 
 vecfieldnew = (vecfieldvw+vecfieldve)*(3/8) + (vecfieldvn+vecfieldvs)*(1/8);
 sdata{2} = vecfieldnew/[1 0; 1/2 sqrt(3)/2];