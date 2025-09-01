function DrawOrientedTriangle(V1,V2,V3)
% DrawOrientedTriangle -- Draw a Triangle with its orientation illustrated
%  Usage
%    DrawOrientedTriangle(V1,V2,V3)
%  Inputs
%    V1,V2,V3      the three vertices of a triangle, 2- or 3- vectors
% 
%  Output          nil
%

V1=V1(:); V2=V2(:); V3=V3(:); % shape as columns
d = length(V1); % dimension, either 2 or 3

% Compute the in-center and the in-radius of the triangle
a = norm(V2-V1); b = norm(V3-V2); c = norm(V1-V3);
inradius = 1/2 * sqrt( (b+c-a)*(c+a-b)*(a+b-c) / (a+b+c) );
Incenter = (b*V1 + c*V2 + a*V3)/(a+b+c);


T1 = V1 + dot(Incenter-V1, V2-V1)/dot(V2-V1,V2-V1) * (V2-V1);
T2 = V2 + dot(Incenter-V2, V3-V2)/dot(V3-V2,V3-V2) * (V3-V2);
theta2 = acos((-c^2 +b^2 +a^2)/(2*a*b));
theta = pi-theta2;

V = [V1 V2 V3]; eN=101;
tt = linspace(0,1.5*pi,eN); s_inradius = .8*inradius;
% Parametrize the in-circle in such as way that the parametrization
% begins at the point where the circle meets the edge V1 V2 (i.e. T1 above),
% then to the tangent point at the edge V2 V3 (T2 above), then to the 
% tangent pt. at V3 V1.
% P: R^2 -> R^d, P(0,0) = Incenter, P(r,0)=T2, P(r*cos(theta),r*sin(theta))=T3
% P(x) = Incenter + M*x, M is dx2.
M = [T1-Incenter, T2-Incenter]*inv([1 cos(theta); 0 sin(theta)])/inradius;
for i=1:eN,
    t = tt(i);
    Pcircle(:,i) = Incenter + M*[s_inradius*cos(t); s_inradius*sin(t)];
end

facecolor = 'g';
if d==2,
    fill(V(1,:), V(2,:), facecolor), hold on,
    plot(Pcircle(1,:),Pcircle(2,:), 'k')
    plot(Pcircle(1,eN),Pcircle(2,eN), 'k>')
elseif d==3,
    fill3(V(1,:), V(2,:), V(3,:), facecolor), hold on,
    plot3(Pcircle(1,:),Pcircle(2,:),Pcircle(3,:), 'k')
    plot3(Pcircle(1,eN),Pcircle(2,eN),Pcircle(3,eN), 'k>')
end

% 
% Copyright (c) 2005. Thomas P.Y. Yu
% 