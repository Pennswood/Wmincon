function [W,dW] = W_PL_Voronoi(cmesh)

V = cmesh{1};
numVerts = length(V);
NL = cmesh{3};

W = 0;
dW = zeros(numVerts,3);
for v = 1:numVerts
    NV = NL{v};    
    V0 = V(v,:);
    LocalV = [V0; V(NV,:)];
    a_v = MixedArea(LocalV);

    dv_av = grad_i_AreaStar(LocalV,0);
    dv_am = grad_i_MixedArea(LocalV,0);

    h_v = -dv_av./(2*a_v);
    Wi = (norm(h_v))^2*a_v;
    W = W + Wi;

    % Central Vertex 
    dW(v,:)=dW(v,:)+(2*diff_i_grad_AreaStar(LocalV,0)*dv_av*a_v-dot(dv_av,dv_av)*dv_am)'./(4*a_v^2);
    for i=1:size(NV,2)
        dW(NV(i),:) = dW(NV(i),:)+(2*dv_av'*diff_i_grad_AreaStar(LocalV,i)*a_v-...
            dot(dv_av,dv_av)*grad_i_MixedArea(LocalV,i)')./(4*a_v^2);
    end
end
end

% Compute Area of Triangle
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

function g = grad_i_MixedArea(V,i)
val = size(V,1)-1;
g = zeros(3,1);
V0 = V(1,:);
if i==0 
  for j=1:val
    P = V(j+1,:);
    if j+2<=val+1
      Q = V(j+2,:);
    else
      Q = V(2,:);
    end

    VP = P-V0;
    VQ = Q-V0;

    if (CheckObtuseTri(V0,P,Q) == 1)
      if dot(VP,VQ) < 0
        g = g + (DTriArea([V0',P',Q'],1)/2);
      else
        g = g + (DTriArea([V0',P',Q'],1)/4);
      end
    else
      dC = grad_voronoi_cell(V0,P,Q);
      g = g + dC(1,:)';
    end

  end

else
  P = V(i+1,:);
  
  if i+2<=val+1
    Q = V(i+2,:);
  else
    Q = V(2,:);
  end

  if i>1
    S = V(i,:);
  else
    S = V(val+1,:);
  end

  if (CheckObtuseTri(V0',P',Q') == 1)
    VP = P-V0;
    VQ = Q-V0;
    if (dot(VP,VQ) < 0)
      g = g + (DTriArea([V0',P',Q'],2)/2);
    else
      g = g + (DTriArea([V0',P',Q'],2)/4);
    end
  else
    dC = grad_voronoi_cell(V0,P,Q);
    g = g + dC(2,:)';
  end
  
  if (CheckObtuseTri(V0',S',P') == 1)
    VP = P-V0;
    VS = S-V0;
    if (dot(VP,VS) < 0)
      g = g + (DTriArea([V0',S',P'],3)/2);
    else
      g = g + (DTriArea([V0',S',P'],3)/4);
    end
  else
    dC = grad_voronoi_cell(V0,S,P);
    g = g + dC(3,:)';
  end
end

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

function H = D2TriArea(V,j)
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

% there is a more elegant way to implement this gradient, we picked the
% lazy way.
function gradC = grad_voronoi_cell(P,Q,R)
px = P(1); py = P(2); pz = P(3);
qx = Q(1); qy = Q(2); qz = Q(3);
rx = R(1); ry = R(2); rz = R(3);
%
t2 = px-qx;
t3 = py-qy;
t4 = pz-qz;
t5 = qx-rx;
t6 = qy-ry;
t7 = qz-rz;
t26 = t2.*t5;
t27 = t3.*t6;
t28 = t4.*t7;
t8 = t26+t27+t28;
t9 = px-rx;
t10 = py-ry;
t11 = pz-rz;
t12 = t9.^2;
t13 = t10.^2;
t14 = t11.^2;
t15 = t12+t13+t14;
t16 = t5.^2;
t17 = t6.^2;
t18 = t7.^2;
t19 = t16+t17+t18;
t34 = t5.*t9;
t35 = t6.*t10;
t36 = t7.*t11;
t20 = t34+t35+t36;
t21 = t2.^2;
t22 = t3.^2;
t23 = t4.^2;
t24 = t21+t22+t23;
t25 = t19.*t24;
t29 = t8.^2;
t30 = t25-t29;
t31 = 1.0./sqrt(t30);
t32 = px.*2.0;
t33 = t15.*t19;
t37 = t20.^2;
t38 = t33-t37;
t39 = 1.0./sqrt(t38);
t40 = qx.*2.0;
t41 = t32-t40;
t42 = rx.*2.0;
t43 = t32-t42;
t44 = py.*2.0;
t45 = qy.*2.0;
t46 = t44-t45;
t47 = 1.0./t30.^(3.0./2.0);
t48 = ry.*2.0;
t49 = t44-t48;
t50 = 1.0./t38.^(3.0./2.0);
t51 = pz.*2.0;
t52 = qz.*2.0;
t53 = t51-t52;
t54 = rz.*2.0;
t55 = t51-t54;
t56 = t20.*t39.*t41.*(1.0./8.0);
t57 = px+rx-t40;
t58 = t40-t42;
t59 = t20.*t39.*t46.*(1.0./8.0);
t60 = py+ry-t45;
t61 = t45-t48;
t62 = t20.*t39.*t53.*(1.0./8.0);
t63 = pz+rz-t52;
t64 = t52-t54;
t65 = px+qx-t42;
t66 = py+qy-t48;
t67 = pz+qz-t54;
gradC = reshape([t56-t5.*t15.*t31.*(1.0./8.0)+t5.*t24.*t39.*...
    (1.0./8.0)-t8.*t31.*t43.*(1.0./8.0)-t8.*t15.*t47.*...
    (t5.*t8.*2.0-t19.*t41).*(1.0./1.6e1)+t20.*t24.*t50.*...
    (t5.*t20.*2.0-t19.*t43).*(1.0./1.6e1),-t56+t9.*t24.*t39.*(1.0./8.0)-...
    t15.*t31.*t57.*(1.0./8.0)+t20.*t24.*t50.*(t9.*t20.*2.0-t15.*t58).*...
    (1.0./1.6e1)-t8.*t15.*t47.*(t19.*t41+t8.*t57.*2.0-t24.*t58).*...
    (1.0./1.6e1),t2.*t15.*t31.*(1.0./8.0)+t8.*t31.*t43.*(1.0./8.0)-t24.*...
    t39.*t65.*(1.0./8.0)+t8.*t15.*t47.*(t2.*t8.*2.0-t24.*t58).*...
    (1.0./1.6e1)+t20.*t24.*t50.*(t19.*t43+t15.*t58-t20.*t65.*2.0).*...
    (1.0./1.6e1),t59-t6.*t15.*t31.*(1.0./8.0)+t6.*t24.*t39.*(1.0./8.0)-...
    t8.*t31.*t49.*(1.0./8.0)-t8.*t15.*t47.*(t6.*t8.*2.0-t19.*t46).*...
    (1.0./1.6e1)+t20.*t24.*t50.*(t6.*t20.*2.0-t19.*t49).*(1.0./1.6e1),...
    -t59+t10.*t24.*t39.*(1.0./8.0)-t15.*t31.*t60.*(1.0./8.0)+t20.*t24.*...
    t50.*(t10.*t20.*2.0-t15.*t61).*(1.0./1.6e1)-t8.*t15.*t47.*(t19.*...
    t46+t8.*t60.*2.0-t24.*t61).*(1.0./1.6e1),t3.*t15.*t31.*(1.0./8.0)+...
    t8.*t31.*t49.*(1.0./8.0)-t24.*t39.*t66.*(1.0./8.0)+t8.*t15.*t47.*...
    (t3.*t8.*2.0-t24.*t61).*(1.0./1.6e1)+t20.*t24.*t50.*(t19.*t49+t15.*...
    t61-t20.*t66.*2.0).*(1.0./1.6e1),t62-t7.*t15.*t31.*(1.0./8.0)+t7.*t24.*...
    t39.*(1.0./8.0)-t8.*t31.*t55.*(1.0./8.0)-t8.*t15.*t47.*(t7.*t8.*2.0-...
    t19.*t53).*(1.0./1.6e1)+t20.*t24.*t50.*(t7.*t20.*2.0-t19.*t55).*...
    (1.0./1.6e1),-t62+t11.*t24.*t39.*(1.0./8.0)-t15.*t31.*t63.*(1.0./8.0)+...
    t20.*t24.*t50.*(t11.*t20.*2.0-t15.*t64).*(1.0./1.6e1)-t8.*t15.*t47.*...
    (t8.*t63.*2.0+t19.*t53-t24.*t64).*(1.0./1.6e1),t4.*t15.*t31.*(1.0./8.0)+...
    t8.*t31.*t55.*(1.0./8.0)-t24.*t39.*t67.*(1.0./8.0)+t8.*t15.*t47.*...
    (t4.*t8.*2.0-t24.*t64).*(1.0./1.6e1)+t20.*t24.*t50.*...
    (t19.*t55+t15.*t64-t20.*t67.*2.0).*(1.0./1.6e1)],[3,3]);
end
