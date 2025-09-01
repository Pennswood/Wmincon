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
function [A,n] = MixedArea(V)

val  = size(V,1)-1;
A = 0;
n = 0;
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
        n = n+1;
        if (dot(VP,VQ) < 0)
            A = A + (TriArea([V0' P' Q'])/2);
        else
            A = A + (TriArea([V0' P' Q'])/4);
        end
    else
       % cot formula
       v1 = P-V0;
       v2 = Q-V0;
       cot1 = dot(-v1,v2-v1)/sqrt(dot(cross(-v1,v2-v1),cross(-v1,v2-v1)));
       cot2 = dot(-v2,v1-v2)/sqrt(dot(cross(-v2,v1-v2),cross(-v2,v1-v2)));
       a1 = dot(v1,v1)*cot2;
       a2 = dot(v2,v2)*cot1;
       A = A + (1/8)*(a1+a2);
       % The following can be replaced by a cot formula
       % E = dot(VP,VP);
       % F = dot(VP,VQ);
       % G = dot(VQ,VQ);
       % C = (.5*[VP' VQ']*inv([E F;F G])*[E;G])';
       % A = A + .5*norm(cross(VQ*.5,C)) +.5*norm(cross(VP*.5,C));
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
t2 = px-rx;
t3 = py-ry;
t4 = pz-rz;
t5 = qx-rx;
t7 = px-qx;
t9 = py-qy;
t12 = qy-ry;
t17 = t7.*t12;
t18 = t5.*t9;
t6 = -t17+t18;
t10 = qz-rz;
t11 = pz-qz;
t20 = t7.*t10;
t21 = t5.*t11;
t8 = -t20+t21;
t23 = t9.*t10;
t24 = t11.*t12;
t13 = t23-t24;
t27 = t2.*t12;
t28 = t3.*t5;
t14 = -t27+t28;
t30 = t2.*t10;
t31 = t4.*t5;
t15 = -t30+t31;
t33 = t3.*t10;
t34 = t4.*t12;
t16 = t33-t34;
t19 = t17-t18;
t22 = t20-t21;
t25 = t13.^2;
t26 = px.*2.0;
t29 = t27-t28;
t32 = t30-t31;
t35 = t16.^2;
t36 = t5.*t7;
t37 = t9.*t12;
t38 = t10.*t11;
t39 = t36+t37+t38;
t40 = t2.^2;
t41 = t3.^2;
t42 = t4.^2;
t43 = t40+t41+t42;
t44 = t19.^2;
t45 = t22.^2;
t46 = t25+t44+t45;
t47 = t2.*t5;
t48 = t3.*t12;
t49 = t4.*t10;
t50 = t47+t48+t49;
t51 = t7.^2;
t52 = t9.^2;
t53 = t11.^2;
t54 = t51+t52+t53;
t55 = t29.^2;
t56 = t32.^2;
t57 = t35+t55+t56;
t58 = 1.0./sqrt(t46);
t59 = 1.0./sqrt(t57);
t60 = py.*2.0;
t61 = 1.0./t46.^(3.0./2.0);
t62 = 1.0./t57.^(3.0./2.0);
t63 = pz.*2.0;
t64 = qx.*2.0;
t65 = t26-t64;
t66 = (t50.*t59.*t65)./8.0;
t67 = qy.*2.0;
t68 = t60-t67;
t69 = (t50.*t59.*t68)./8.0;
t70 = qz.*2.0;
t71 = t63-t70;
t72 = (t50.*t59.*t71)./8.0;
t73 = rx.*2.0;
t74 = t26-t73;
t75 = ry.*2.0;
t76 = t60-t75;
t77 = rz.*2.0;
t78 = t63-t77;
gradC = reshape([t66-(t5.*t43.*1.0./sqrt(t25+t6.^2+t8.^2))./8.0+(t5.*t54.*1.0./sqrt(t35+t14.^2+t15.^2))./8.0-(t39.*t58.*t74)./8.0+(t39.*t43.*t61.*(t12.*t19.*2.0+t10.*t22.*2.0))./1.6e1-(t50.*t54.*t62.*(t12.*t29.*2.0+t10.*t32.*2.0))./1.6e1,-t66-(t43.*t58.*(px+rx-t64))./8.0+(t2.*t54.*t59)./8.0-(t39.*t43.*t61.*(t3.*t19.*2.0+t4.*t22.*2.0))./1.6e1+(t50.*t54.*t62.*(t3.*t29.*2.0+t4.*t32.*2.0))./1.6e1,t54.*t59.*(px+qx-t73).*(-1.0./8.0)+(t7.*t43.*t58)./8.0+(t39.*t58.*t74)./8.0+(t39.*t43.*t61.*(t9.*t19.*2.0+t11.*t22.*2.0))./1.6e1-(t50.*t54.*t62.*(t9.*t29.*2.0+t11.*t32.*2.0))./1.6e1,t69-(t12.*t43.*t58)./8.0+(t12.*t54.*t59)./8.0-(t39.*t58.*t76)./8.0+(t39.*t43.*t61.*(t10.*t13.*2.0-t5.*t19.*2.0))./1.6e1-(t50.*t54.*t62.*(t10.*t16.*2.0-t5.*t29.*2.0))./1.6e1,-t69-(t43.*t58.*(py+ry-t67))./8.0+(t3.*t54.*t59)./8.0-(t39.*t43.*t61.*(t4.*t13.*2.0-t2.*t19.*2.0))./1.6e1+(t50.*t54.*t62.*(t4.*t16.*2.0-t2.*t29.*2.0))./1.6e1,t54.*t59.*(py+qy-t75).*(-1.0./8.0)+(t9.*t43.*t58)./8.0+(t39.*t58.*t76)./8.0+(t39.*t43.*t61.*(t11.*t13.*2.0-t7.*t19.*2.0))./1.6e1-(t50.*t54.*t62.*(t11.*t16.*2.0-t7.*t29.*2.0))./1.6e1,t72-(t10.*t43.*t58)./8.0+(t10.*t54.*t59)./8.0-(t39.*t58.*t78)./8.0-(t39.*t43.*t61.*(t12.*t13.*2.0+t5.*t22.*2.0))./1.6e1+(t50.*t54.*t62.*(t12.*t16.*2.0+t5.*t32.*2.0))./1.6e1,-t72-(t43.*t58.*(pz+rz-t70))./8.0+(t4.*t54.*t59)./8.0+(t39.*t43.*t61.*(t3.*t13.*2.0+t2.*t22.*2.0))./1.6e1-(t50.*t54.*t62.*(t3.*t16.*2.0+t2.*t32.*2.0))./1.6e1,t54.*t59.*(pz+qz-t77).*(-1.0./8.0)+(t11.*t43.*t58)./8.0+(t39.*t58.*t78)./8.0-(t39.*t43.*t61.*(t9.*t13.*2.0+t7.*t22.*2.0))./1.6e1+(t50.*t54.*t62.*(t9.*t16.*2.0+t7.*t32.*2.0))./1.6e1],[3,3]);

end
