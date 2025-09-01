function [W,dW] = W_PL_Centroid(cmesh)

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
    a_v = AreaStar(LocalV)/3; 
    dv_av = grad_i_AreaStar(LocalV,0);
    h_v = -dv_av./(2*a_v);
    %
    Wi = (norm(h_v))^2*a_v;
    W = W + Wi;
    %
    dW(v,:)=dW(v,:)+(2*diff_i_grad_AreaStar(LocalV,0)*dv_av*a_v-...
        dot(dv_av,dv_av)*dv_av/3)'./(4*a_v^2);
    
    for i=1:length(NV)
        dW(NV(i),:) = dW(NV(i),:)+(2*dv_av'*diff_i_grad_AreaStar(LocalV,i)*a_v-...
            dot(dv_av,dv_av)*grad_i_AreaStar(LocalV,i)'/3)./(4*a_v^2);
    end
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
if i==1
    DA = cross(n,e1)/2;
elseif i==2
    DA = cross(n,e2)/2;
elseif i==3
    DA = cross(n,e3)/2;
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
        if j+2<=val+1, Q = V(j+2,:);
        else
            Q = V(2,:);
        end
        H = H + D2TriArea([V0',P',Q'],1);
    end
else
    P = V(i+1,:);
    if i+2<=val+1, Q = V(i+2,:);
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
