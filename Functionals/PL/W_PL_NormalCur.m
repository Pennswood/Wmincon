function [W,dW] = W_PL_NormalCur(cmesh)
% We (PB and TY) checked that this discrete W-energy is the same as what is
% called 'star_normal_sq_mean_curvature' and 'star_perp_sq_mean_curvature'
% in the Surface Evolver (version 2.70, August 25, 2013)

V = cmesh{1};
numVerts = length(V);
NL = cmesh{3};

W = 0;
dW = zeros(numVerts,3);
for v = 1:numVerts
    NV = NL{v}; % neighbor list of vertex v
    V0 = V(v,:);
    LocalV = [V0; V(NV,:)];
    %
    A = AreaStar(LocalV);
    gA = grad_i_AreaStar(LocalV,0); % area gradient
    gV = grad_Volume(LocalV(2:end,:)); % volume gradient
    h_v = -(3/2)*dot(gA,gA)/dot(gV,gA);  
    %
    Wv = h_v^2*A/3;
    W = W + Wv;
    %
    T1 = A*2*dot(gA,gA)*2*diff_i_grad_AreaStar(LocalV,0)'*gA + ...
        dot(gA,gA)^2*gA;
    T2 = 2*dot(gV,gA)*diff_i_grad_AreaStar(LocalV,0)'*gV;
    gWv_0 = ((3/4)/dot(gV,gA)^4) * ( dot(gV,gA)^2*T1 - dot(gA,gA)^2*A*T2 );
    dW(v,:)=dW(v,:)+gWv_0';
    %
    for i=1:length(NV)
        T1 = A*2*dot(gA,gA)*2*diff_i_grad_AreaStar(LocalV,i)'*gA + ...
            dot(gA,gA)^2*grad_i_AreaStar(LocalV,i);
        T2 = 2*dot(gV,gA)*(diff_i_grad_AreaStar(LocalV,i)'*gV+ ...
            diff_i_grad_Volume(LocalV(2:end,:),i)*gA);
        gWv_i = ((3/4)/dot(gV,gA)^4) * ( dot(gV,gA)^2*T1 - dot(gA,gA)^2*A*T2 );
        dW(NV(i),:) = dW(NV(i),:)+gWv_i';
    end
end
end

function G=grad_Volume(V) % ||G||="fictitious base area"
val = size(V,1);
G = zeros(3,1);
for j = 1:val
    P = V(j,:);
    if j < val
        Q = V(j+1,:);
    else
        Q = V(1,:);
    end
    Ji = [P; Q];
    G(1) = G(1) + det(Ji(:,[2,3]));
    G(2) = G(2) + det(Ji(:,[3,1]));
    G(3) = G(3) + det(Ji(:,[1,2]));    
end
G = G/6; % gradient of the "volume of pyramid with base vertices V"
         % if the vertices in V are coplanar, then ||G|| is 1/3 the area of the polygon
G = G*3; % now, ||G||="fictitious base area"
end

function H = diff_i_grad_Volume(V,i)
val = size(V,1);
if i==0
    H=zeros(3);
else
    if i<val, Vnext=V(i+1,:); else Vnext=V(1,:); end
    if i>1, Vprev=V(i-1,:); else Vprev=V(val,:); end
    H = [[0; Vnext(3)-Vprev(3); Vprev(2)-Vnext(2)], ...
        [Vprev(3)-Vnext(3); 0; Vnext(1)-Vprev(1)], ...
        [Vnext(2)-Vprev(2) ; Vprev(1)-Vnext(1); 0]]/6; %/6 comes from vol. of tet.
    H = H*3; % Brakke's convention of grad_Volume = area of "base"
end
end

function A = TriArea(V)
u = V(:,3)-V(:,1);
v = V(:,2)-V(:,1);
A = norm(cross(u,v))/2;
end

function DA = DTriArea(V,i)
e1 = V(:,3)-V(:,2);
e2 = V(:,1)-V(:,3);
e3 = V(:,2)-V(:,1);
n = cross(e2,e3)./norm(cross(e2,e3));
if i==1,DA = cross(n,e1)/2;
elseif i==2,DA = cross(n,e2)/2;
elseif i==3,DA = cross(n,e3)/2;
end
end

function A_v = AreaStar(V) % area of the 'star' around a vertex
val = size(V,1)-1;
triangle_areas = zeros(val,1);
for j = 1:val
    P = V(j+1,:);
    if j+2<=val+1, Q = V(j+2,:);
    else
        Q = V(2,:);
    end
    V0 = V(1,:);
    triangle_areas(j) = TriArea([V0',P',Q']);
end
A_v = sum(triangle_areas);
end

function g = grad_i_AreaStar(V,i) % grad_Vi AreaStar
val = size(V,1)-1;
g = zeros(3,1);
V0 = V(1,:);
if i==0 % grad_V a_v
    for j = 1:val
        P = V(j+1,:);
        if j+2<=val+1, Q = V(j+2,:);
        else
            Q = V(2,:);
        end
        g = g + DTriArea([V0',P',Q'],1);
    end
else % grad_Vi a_v
    P = V(i+1,:);
    if i+2<=val+1, Q = V(i+2,:);
    else
        Q = V(2,:);
    end
    if i>1, S = V(i,:);
    else
        S = V(val+1,:);
    end
    g = DTriArea([V0',P',Q'],2) + DTriArea([V0',S',P'],3);
end
end

function H = diff_i_grad_AreaStar(V,i) % D_Vi (grad_V0 AreaStar)
val = size(V,1)-1;
H = zeros(3,3);
V0 = V(1,:);
if i==0
    for j = 1:val
        P = V(j+1,:);
        if j+2<=val+1, 
            Q = V(j+2,:);
        else
            Q = V(2,:);
        end
        H = H + D2TriArea([V0',P',Q'],1);
    end
else
    P = V(i+1,:);
    if i+2<=val+1, 
        Q = V(i+2,:);
    else
        Q = V(2,:);
    end
    if i>1, S = V(i,:);
    else
        S = V(val+1,:);
    end
    H = D2TriArea([V0',P',Q'],2) + D2TriArea([V0',S',P'],3);
end
end

function H = D2TriArea(V,j) % used only by diff_i_grad_AreaStar()
e1 = V(:,3)-V(:,2);
e2 = V(:,1)-V(:,3);
e3 = V(:,2)-V(:,1);
cp = cross(e2,e3);
if j==1
    H = cp*cp'*dot(e1,e1)/(2*dot(cp,cp)^(3/2));
elseif j==2
    d =[- (V(2,1) - V(2,3))*(V(2,2) - V(2,3)) - (V(3,1) - V(3,3))*(V(3,2) - V(3,3)),...
        (V(1,1) - V(1,2))*(V(2,1) - V(2,3)) - (V(1,1) - V(1,3))*(V(2,1) - V(2,2)) + (V(1,1) - V(1,3))*(V(2,2) - V(2,3)),...
        (V(1,1) - V(1,2))*(V(3,1) - V(3,3)) - (V(1,1) - V(1,3))*(V(3,1) - V(3,2)) + (V(1,1) - V(1,3))*(V(3,2) - V(3,3));...
        (V(1,1) - V(1,3))*(V(2,1) - V(2,2)) - (V(1,1) - V(1,2))*(V(2,1) - V(2,3)) + (V(1,2) - V(1,3))*(V(2,1) - V(2,3)),...
        - (V(1,1) - V(1,3))*(V(1,2) - V(1,3)) - (V(3,1) - V(3,3))*(V(3,2) - V(3,3)),...
        (V(2,1) - V(2,2))*(V(3,1) - V(3,3)) - (V(2,1) - V(2,3))*(V(3,1) - V(3,2)) + (V(2,1) - V(2,3))*(V(3,2) - V(3,3));...
        (V(1,1) - V(1,3))*(V(3,1) - V(3,2)) - (V(1,1) - V(1,2))*(V(3,1) - V(3,3)) + (V(1,2) - V(1,3))*(V(3,1) - V(3,3)),...
        (V(2,1) - V(2,3))*(V(3,1) - V(3,2)) - (V(2,1) - V(2,2))*(V(3,1) - V(3,3)) + (V(2,2) - V(2,3))*(V(3,1) - V(3,3)),...
        - (V(1,1) - V(1,3))*(V(1,2) - V(1,3)) - (V(2,1) - V(2,3))*(V(2,2) - V(2,3))];
    H = (d*TriArea(V)-cross(cp,e1)*(DTriArea(V,2))')./(4*(TriArea(V))^2);
elseif j==3
    d = [(V(2,1) - V(2,2))*(V(2,2) - V(2,3)) + (V(3,1) - V(3,2))*(V(3,2) - V(3,3)),...
        (V(1,1) - V(1,3))*(V(2,1) - V(2,2)) - (V(1,1) - V(1,2))*(V(2,1) - V(2,3)) - (V(1,1) - V(1,2))*(V(2,2) - V(2,3)),...
        (V(1,1) - V(1,3))*(V(3,1) - V(3,2)) - (V(1,1) - V(1,2))*(V(3,1) - V(3,3)) - (V(1,1) - V(1,2))*(V(3,2) - V(3,3));...
        (V(1,1) - V(1,2))*(V(2,1) - V(2,3)) - (V(1,1) - V(1,3))*(V(2,1) - V(2,2)) - (V(1,2) - V(1,3))*(V(2,1) - V(2,2)),...
        (V(1,1) - V(1,2))*(V(1,2) - V(1,3)) + (V(3,1) - V(3,2))*(V(3,2) - V(3,3)),...
        (V(2,1) - V(2,3))*(V(3,1) - V(3,2)) - (V(2,1) - V(2,2))*(V(3,1) - V(3,3)) - (V(2,1) - V(2,2))*(V(3,2) - V(3,3));...
        (V(1,1) - V(1,2))*(V(3,1) - V(3,3)) - (V(1,1) - V(1,3))*(V(3,1) - V(3,2)) - (V(1,2) - V(1,3))*(V(3,1) - V(3,2)),...
        (V(2,1) - V(2,2))*(V(3,1) - V(3,3)) - (V(2,1) - V(2,3))*(V(3,1) - V(3,2)) - (V(2,2) - V(2,3))*(V(3,1) - V(3,2)),...
        (V(1,1) - V(1,2))*(V(1,2) - V(1,3)) + (V(2,1) - V(2,2))*(V(2,2) - V(2,3))];
    H = (d*TriArea(V)-cross(cp,e1)*(DTriArea(V,3))')./(4*(TriArea(V))^2);
end
end
