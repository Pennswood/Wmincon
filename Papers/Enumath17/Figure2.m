function Figure2(n)
% valence of n-gon
if nargin==0, n = 6; end
N = 0:(n-1);

% vertex list
x = [0,cos(2*pi*N/n)];
y = [0,sin(2*pi*N/n)];
z = [0,zeros(1,n)];
V = [x' y' z']; 

heights = 0:.01:4;
for i = 1:length(heights)
    % update z-coordinate
    V(1,3) = heights(i);
    A = AreaStar(V);
    a_v = A/3;
    a_m = MixedArea(V);
    a_c = CotArea(V);
    
    gA = grad_i_AreaStar(V,0); % area gradient
    gV = grad_Volume(V(2:end,:)); % volume gradient
    
    h_v_effArea = -3*norm(gA)./(2*norm(gV));
    h_v_normalCur = -(3/2)*dot(gA,gA)/dot(gV,gA);
    h_v_HKS = -norm(gA)./(2*a_v); 
    h_v_MDSB = -norm(gA)./(2*a_m); 
    % h_v_COT =  -norm(gA)./(2*a_c);
    
    H_EffArea(i) = abs(h_v_effArea);
    H_NormalCur(i) = abs(h_v_normalCur);
    H_HKS(i) = abs(h_v_HKS);
    H_MDSB(i) = abs(h_v_MDSB);
end

figure; hold on
plot(heights,[H_EffArea; H_NormalCur; H_HKS; H_MDSB],'LineWidth',2);
legend({'$H_{\rm EffAreaCur}$','$H_{\rm NormalCur}$','$H_{\rm HKS}$',...
    '$H_{\rm MDSB}$'},'Interpreter','latex','fontsize',24);
xlabel('z value of v');
ylabel('Discrete mean curvature at v');


figure, 
for i=2:n, hold on
    plot3([V(i,1),V(i+1,1)],[V(i,2),V(i+1,2)],[V(i,3),V(i+1,3)],'k','LineWidth',2)
end
plot3([V(n+1,1),V(2,1)],[V(n+1,2),V(2,2)],[V(n+1,3),V(2,3)],'k','LineWidth',2)
for i=2:(n+1),
    plot3([V(i,1),0],[V(i,2),0],[V(i,3),.3],'k','LineWidth',2)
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

function A = TriArea(V)
u = V(:,3)-V(:,1);
v = V(:,2)-V(:,1);
A = norm(cross(u,v))/2;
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

% Compute the mixed area of the 1-ring
function A = CotArea(V)

val  = size(V,1)-1;
A = 0;

for j = 1:val
    P = V(j+1,:);
    
    if j+2<=val+1
        Q = V(j+2,:);
    else
        Q = V(2,:);
    end
    
    V0 = V(1,:);
    VP = P-V0;
    VQ = Q-V0;
    
    % The following can be replaced by a cot formula
    E = dot(VP,VP);
    F = dot(VP,VQ);
    G = dot(VQ,VQ);
    C = (.5*[VP' VQ']*inv([E F;F G])*[E;G])';
    A = A + .5*norm(cross(VQ*.5,C)) +.5*norm(cross(VP*.5,C));
end
end

% Compute the mixed area of the 1-ring
function A = MixedArea(V)

val  = size(V,1)-1;
A = 0;

for j = 1:val
    P = V(j+1,:);
    
    if j+2<=val+1
        Q = V(j+2,:);
    else
        Q = V(2,:);
    end
    
    V0 = V(1,:);
    VP = P-V0;
    VQ = Q-V0;
    
    if (CheckObtuseTri(V0,P,Q) == 1)
        if (dot(VP,VQ) < 0)
            A = A + (TriArea([V0' P' Q'])/2);
        else
            A = A + (TriArea([V0' P' Q'])/4);
        end
    else
        % The following can be replaced by a cot formula
        E = dot(VP,VP);
        F = dot(VP,VQ);
        G = dot(VQ,VQ);
        C = (.5*[VP' VQ']*inv([E F;F G])*[E;G])';
        A = A + .5*norm(cross(VQ*.5,C)) +.5*norm(cross(VP*.5,C));
    end
end
end

function bool = CheckObtuseTri(P, Q, R)
l1 = norm(P-Q);
l2 = norm(P-R);
l3 = norm(Q-R);
L = sort([l1 l2 l3]);
if (L(1)^2 + L(2)^2) < L(3)^2
    bool = 1;
else
    bool = 0;
end
end