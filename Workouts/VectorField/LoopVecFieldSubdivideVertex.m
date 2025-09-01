function  sdata = LoopVecFieldSubdivideVertex(v)

% sdata{1}   --   coordinates of new vertex, 1-by-3 vector
% sdata{2}   --   tangent vector at new vertex, 1-by-2 vector

global VL FL NL EL EFL VecFieldL

NLv=NL{v};
k=length(NLv);
Interior = (EFL(NLv(1),NLv(k))>0) & (k>2);

if Interior % Not a boundary vertex
    if k==6
        beta=1/16;
        center=5/8;
    else
        beta=(1/k)*((5/8)-((3/8)+((1/4)*cos(2*pi/k)))^2); % original Loop scheme
        % beta=3/(8*k); % from Warren
        center=1-(k*beta);
    end
    sdata{1}=center*VL(v,:)+beta*sum(VL(NLv,:));
    
% else % A boundary vertex
%     n1=VL(NLv(1),:);
%     n2=VL(NLv(k),:);
%     sdata=(3/4)*VL(v,:)+(1/8)*(n1+n2);
end

% assume NLv is clockwise
theta = 2*pi/k;
vecfieldcenter = VecFieldL(NLv(1),1)*[1 0] + VecFieldL(NLv(1),2)*[cos(-theta) sin(-theta)];

w = NLv(1);
NLw = NL{w};
val = length(NLw);
alpha = 2*pi/val;
ind = find(NLw==v);
if ((ind<val & NLw(ind+1)==NLv(k)) | (ind == val & NLw(1)==NLv(k)))  % if NLw is clockwise
    vecfield(1,:) = VecFieldL(w,1)*[cos(pi+(ind-1)*alpha) sin(pi+(ind-1)*alpha)] + VecFieldL(w,2)*[cos(pi+(ind-1)*alpha) sin(pi+(ind-1)*alpha)];
else % NLw is anti-clockwise
    vecfield(1,:) = VecFieldL(w,1)*[cos(pi-(ind-1)*alpha) sin(pi-(ind-1)*alpha)] + VecFieldL(w,2)*[cos(pi-(ind-1)*alpha) sin(pi-(ind-1)*alpha)];
end

for i = 2:k
    w = NLv(i);
    NLw = NL{w};
    val = length(NLw);
    alpha = 2*pi/val;
    ind = find(NLw==v);
    if ((ind<val & NLw(ind+1)==NLv(i-1)) | (ind == val & NLw(1)==NLv(i-1)))  % if NLw is clockwise
        vecfield(i,:) = VecFieldL(w,1)*[cos(pi-(i-1)*theta+(ind-1)*alpha) sin(pi-(i-1)*theta+(ind-1)*alpha)] + VecFieldL(w,2)*[cos(pi-(i-1)*theta+(ind-1)*alpha) sin(pi-(i-1)*theta+(ind-1)*alpha)];
    else % NLw is anti-clockwise
        vecfield(i,:) = VecFieldL(w,1)*[cos(pi-(i-1)*theta-(ind-1)*alpha) sin(pi-(i-1)*theta-(ind-1)*alpha)] + VecFieldL(w,2)*[cos(pi-(i-1)*theta-(ind-1)*alpha) sin(pi-(i-1)*theta-(ind-1)*alpha)];
    end
end

vecfieldnew = center*vecfieldcenter+beta*sum(vecfield);
sdata{2} = vecfieldnew/[1 0; cos(theta) -sin(theta)];