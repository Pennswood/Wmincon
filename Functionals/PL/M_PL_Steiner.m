function [M,dM] = M_PL_Steiner(cmesh)

% We assume that the input mesh is closed and orientatble (so the surface
% has an inside and outside), and all the faces are oriented in a
% counterclockwise way for a viewer outside the surface.

V = cmesh{1};
EI = cmesh{4};
numEdges = length(EI{1});
numVerts = length(V);
M = 0;
dM = zeros(numVerts,3);

for i = 1:numEdges
    edge = EI{1}(i,:);
    v1 = edge(1);
    v0 = edge(2);
    
    % use EI{2}
    F1 = cmesh{2}(EI{2}(v0,v1),:);
    F2 = cmesh{2}(EI{2}(v1,v0),:);
    f1 = mod(2-find(F1==v0),3);
    f2 = mod(2-find(F2==v0),3);
    F1 = circshift(F1,f1);
    F2 = circshift(F2,f2);
    if F1(1) == v1 && F2(3) == v1
        v3 = F1(3);
        v2 = F2(1);
    elseif F1(3) == v1 && F2(1) == v1
        v2 = F1(1);
        v3 = F2(3);
    else
        error('The input mesh is not consistently oriented.')
    end
        
    V0 = V(v0,:);
    V1 = V(v1,:);
    V2 = V(v2,:);
    V3 = V(v3,:);
    
    b1 = (V1-V0)';
    b2 = (V2-V0)';
    b3 = (V3-V0)';
    l = norm(b1);
    n = compute_N1(V0,V1,V2);
    
    % Create reference frame
    N1 = dot(b1,b1)*b2-dot(b2,b1)*b1;
    N2 = cross(b1,N1);
        
    y = dot(b3,N2);
    x = dot(b3,N1)*l;
    
    theta = pi-atan2_shift(y,x);
    
    % a cleaner way to compute this angle (theta) can be found on Page 227 
    % of Brakke's manual (however the way to compute the sign is not stated 
    % there.)
    M = M + l*theta;
    
    dN1dv0x = -2*(V1(1)-V0(1))*b2 + dot(b1,b1)*[-1;0;0] -((2*V0(1)-V1(1)-V2(1))*b1+dot(b1,b2)*[-1;0;0]);
    dN1dv0y = -2*(V1(2)-V0(2))*b2 + dot(b1,b1)*[0;-1;0] -((2*V0(2)-V1(2)-V2(2))*b1+dot(b1,b2)*[0;-1;0]);
    dN1dv0z = -2*(V1(3)-V0(3))*b2 + dot(b1,b1)*[0;0;-1] -((2*V0(3)-V1(3)-V2(3))*b1+dot(b1,b2)*[0;0;-1]);
        
    % The last 3 lines can be vectorized as follows (and so do the latter lines):
    % dN1dv0 = -2*b2*(V1-V0) - dot(b1,b1)*eye(3) - b1*(2*V0-V1-V2) + dot(b1,b2)*eye(3);
    % but this is not going to help the CUDA version.
    
    dN1dv1x = 2*b1(1)*b2-(b2(1)*b1)-(dot(b1,b2))*[1;0;0];
    dN1dv1y = 2*b1(2)*b2-(b2(2)*b1)-(dot(b1,b2))*[0;1;0];
    dN1dv1z = 2*b1(3)*b2-(b2(3)*b1)-(dot(b1,b2))*[0;0;1];
    
    dN1dv2x = dot(b1,b1)*[1;0;0] - (V1(1)-V0(1))*b1;
    dN1dv2y = dot(b1,b1)*[0;1;0] - (V1(2)-V0(2))*b1;
    dN1dv2z = dot(b1,b1)*[0;0;1] - (V1(3)-V0(3))*b1;
    
    dXdv0x = ((b3(2)*b1(3)-b3(3)*b1(2))*dN1dv0x(1)) + ...
        ((b3(3)*b1(1)-b3(1)*b1(3))*dN1dv0x(2)) + ...
        ((b3(1)*b1(2)-b3(2)*b1(1))*dN1dv0x(3)) + n(2)*(b1(3)-b3(3))+n(3)*(b3(2)-b1(2));
    dXdv0y = ((b3(2)*b1(3)-b3(3)*b1(2))*dN1dv0y(1)) + ...
        ((b3(3)*b1(1)-b3(1)*b1(3))*dN1dv0y(2)) + ...
        ((b3(1)*b1(2)-b3(2)*b1(1))*dN1dv0y(3)) + n(1)*(b3(3)-b1(3))+n(3)*(b1(1)-b3(1));
    dXdv0z = ((b3(2)*b1(3)-b3(3)*b1(2))*dN1dv0z(1)) + ...
        ((b3(3)*b1(1)-b3(1)*b1(3))*dN1dv0z(2)) + ...
        ((b3(1)*b1(2)-b3(2)*b1(1))*dN1dv0z(3)) + n(1)*(b1(2)-b3(2))+n(2)*(b3(1)-b1(1));    
    dXdv1x = ((b3(2)*b1(3)-b3(3)*b1(2))*dN1dv1x(1)) + ...
        ((b3(3)*b1(1)-b3(1)*b1(3))*dN1dv1x(2)) + ...
        ((b3(1)*b1(2)-b3(2)*b1(1))*dN1dv1x(3)) + n(2)*b3(3)-n(3)*b3(2);
    dXdv1y = ((b3(2)*b1(3)-b3(3)*b1(2))*dN1dv1y(1)) + ...
        ((b3(3)*b1(1)-b3(1)*b1(3))*dN1dv1y(2)) + ...
        ((b3(1)*b1(2)-b3(2)*b1(1))*dN1dv1y(3)) + n(3)*b3(1)-n(1)*b3(3);
    dXdv1z = ((b3(2)*b1(3)-b3(3)*b1(2))*dN1dv1z(1)) + ...
        ((b3(3)*b1(1)-b3(1)*b1(3))*dN1dv1z(2)) + ...
        ((b3(1)*b1(2)-b3(2)*b1(1))*dN1dv1z(3)) + n(1)*b3(2)-n(2)*b3(1);
    dXdv2x = (b3(2)*b1(3)-b3(3)*b1(2))*dN1dv2x(1) + ...
        (b3(3)*b1(1)-b3(1)*b1(3))*dN1dv2x(2) + ...
        (b3(1)*b1(2)-b3(2)*b1(1))*dN1dv2x(3);
    dXdv2y = (b3(2)*b1(3)-b3(3)*b1(2))*dN1dv2y(1) + ...
        (b3(3)*b1(1)-b3(1)*b1(3))*dN1dv2y(2) + ...
        (b3(1)*b1(2)-b3(2)*b1(1))*dN1dv2y(3);
    dXdv2z = (b3(2)*b1(3)-b3(3)*b1(2))*dN1dv2z(1) + ...
        (b3(3)*b1(1)-b3(1)*b1(3))*dN1dv2z(2) + ...
        (b3(1)*b1(2)-b3(2)*b1(1))*dN1dv2z(3);
    dXdv3x = n(3)*b1(2)-n(2)*b1(3);
    dXdv3y = n(1)*b1(3)-n(3)*b1(1);
    dXdv3z = n(2)*b1(1)-n(1)*b1(2);
    
    dYdv0x = (dot(b3,dN1dv0x)-n(1))*norm(b1)-((dot(b3,n)*(V1(1)-V0(1)))/norm(b1));
    dYdv0y = (dot(b3,dN1dv0y)-n(2))*norm(b1)-((dot(b3,n)*(V1(2)-V0(2)))/norm(b1));
    dYdv0z = (dot(b3,dN1dv0z)-n(3))*norm(b1)-((dot(b3,n)*(V1(3)-V0(3)))/norm(b1));
    dYdv1x = dot(b3,dN1dv1x)*norm(b1) + (dot(b3,n)*(V1(1)-V0(1)))/norm(b1);
    dYdv1y = dot(b3,dN1dv1y)*norm(b1) + (dot(b3,n)*(V1(2)-V0(2)))/norm(b1);
    dYdv1z = dot(b3,dN1dv1z)*norm(b1) + (dot(b3,n)*(V1(3)-V0(3)))/norm(b1);
    dYdv2x = dot(b3,dN1dv2x)*norm(b1);
    dYdv2y = dot(b3,dN1dv2y)*norm(b1);
    dYdv2z = dot(b3,dN1dv2z)*norm(b1);
    dYdv3x = n(1)*norm(b1);
    dYdv3y = n(2)*norm(b1);
    dYdv3z = n(3)*norm(b1);
    
    dThetadX =  x/(x^2+y^2);
    dThetadY = -y/(x^2+y^2);
        
    dMV0 = l*(dThetadX*[dXdv0x,dXdv0y,dXdv0z] + dThetadY*[dYdv0x,dYdv0y,dYdv0z]) + ...
           -theta*(b1'./l);
    dMV1 = l*(dThetadX*[dXdv1x,dXdv1y,dXdv1z] + dThetadY*[dYdv1x,dYdv1y,dYdv1z]) + ...
            theta*(b1'./l);
    dMV2 = l*(dThetadX*[dXdv2x,dXdv2y,dXdv2z] + dThetadY*[dYdv2x,dYdv2y,dYdv2z]);
    dMV3 = l*(dThetadX*[dXdv3x,dXdv3y,dXdv3z] + dThetadY*[dYdv3x,dYdv3y,dYdv3z]);
    
    dM(v0,:) = dM(v0,:)+dMV0;
    dM(v1,:) = dM(v1,:)+dMV1;
    dM(v2,:) = dM(v2,:)+dMV2;
    dM(v3,:) = dM(v3,:)+dMV3;
end
M = -M/2;
dM = -dM/2;
end

function alpha = atan2_shift(y,x)
alpha = atan2(y,x);
if alpha<0
    alpha=alpha+2*pi;
end
end

function n = compute_N1(v0,v1,v2)
b1 = v1-v0;
b2 = v2-v0;
n = dot(b1,b1)*b2-dot(b2,b1)*b1;
end
