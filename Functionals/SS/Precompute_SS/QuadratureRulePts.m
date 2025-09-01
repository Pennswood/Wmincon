function [U,V] = QuadratureRulePts (N,Triangle)

if nargin < 2
    Triangle = [[0;0],[1;0],[0;1]];
end

mesh = SampleRefTriangle(N, Triangle);
a = 2/7-1/21*15^(1/2);
b = 2/7+1/21*15^(1/2);
fn = size(mesh{2},1);
U = zeros(7*fn,1); V = zeros(7*fn,1);
v1 = mesh{2}(:,1); v2 = mesh{2}(:,2); v3 = mesh{2}(:,3);
uu1 = mesh{1}(v1,1); uu2 = mesh{1}(v2,1); uu3 = mesh{1}(v3,1);
vv1 = mesh{1}(v1,2); vv2 = mesh{1}(v2,2); vv3 = mesh{1}(v3,2);
%% define all the seven points in each triangle
% points whose barycentric coordinates are (1/3, 1/3, 1/3)
U(1:fn) = 1/3*uu1+1/3*uu2+1/3*uu3;  
V(1:fn) = 1/3*vv1+1/3*vv2+1/3*vv3;
% points whose barycentric coordinates are (a,a,1-2a), (a,1-2a,a), (1-2a,a,a)
U(fn+1:2*fn) = a*uu1+a*uu2+(1-2*a)*uu3;    V(fn+1:2*fn) = a*vv1+a*vv2+(1-2*a)*vv3;
U(2*fn+1:3*fn) = a*uu1+(1-2*a)*uu2+a*uu3;  V(2*fn+1:3*fn) = a*vv1+(1-2*a)*vv2+a*vv3;
U(3*fn+1:4*fn) = (1-2*a)*uu1+a*uu2+a*uu3;  V(3*fn+1:4*fn) = (1-2*a)*vv1+a*vv2+a*vv3;
% points whose barycentric coordinates are (b,b,1-2b), (b,1-2b,b), (1-2b,b,b)
U(4*fn+1:5*fn) = b*uu1+b*uu2+(1-2*b)*uu3;  V(4*fn+1:5*fn) = b*vv1+b*vv2+(1-2*b)*vv3;
U(5*fn+1:6*fn) = b*uu1+(1-2*b)*uu2+b*uu3;  V(5*fn+1:6*fn) = b*vv1+(1-2*b)*vv2+b*vv3;
U(6*fn+1:7*fn) = (1-2*b)*uu1+b*uu2+b*uu3;  V(6*fn+1:7*fn) = (1-2*b)*vv1+b*vv2+b*vv3;
