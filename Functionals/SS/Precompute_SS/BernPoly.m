function [B,BU,BV,BUU,BUV,BVV] = BernPoly(CD,U, V, Triangle)
% BernPoly – Evaluate Bernstein-Bezeir polynomial basis at given (U,V)
%  Usage
%    [B,BU,BV,BUU,BUV,BVV] = BernPoly(CD,U, V, Triangle)
%  Inputs
%   CD            a list of the set {(i,j,k): i+j+k=D},
%   U,V           the (U,V) coordinates in the reference triangle, column vectors
%   Triangle      Reference triangle, a 2x3 matrix, optional. Default=[[0;0],[1;0];[0;1]]
%  Outputs
%   B, BU,
%   BV, BUU,      Bernstein-Bezier bases for points in (U,V)
%   BUV, BVV
% 

if nargin < 4
    Triangle = [[0;0],[1;0],[0;1]];
end

r = size(CD,1); D = (sqrt(1+8*r)-3)/2;

I=CD(:,1);
J=CD(:,2);
K=CD(:,3);
% Get combinatoric coefficients
% fac=factorial(D)./(factorial(I).*factorial(J).*factorial(K));
fac = I;
for k=1:length(I), fac(k) = nchoosek(D,I(k))*nchoosek(D-I(k),J(k)); end

% Convert to barycentric
U=U(:)'; V=V(:)';
[BC,~,~] = Cartesian2Barycentric([U;V], Triangle);
u=BC(1,:)'; v=BC(2,:)'; w=BC(3,:)';

% 1st order coefficients
coefu=I;
coefv=J;
coefw=K;

% define powers for 1st and 2nd order derivatives
subone=ones(size(coefu));
CDu=coefu-subone+(coefu<1);
CDv=coefv-subone+(coefv<1);
CDw=coefw-subone+(coefw<1);
CDuu=CDu-subone+(CDu<1);
CDvv=CDv-subone+(CDv<1);
CDww=CDw-subone+(CDw<1);
% 2nd order coefficients
coefuu=coefu.*CDu;
coefvv=coefv.*CDv;
coefww=coefw.*CDw;

% for i=1:r
%     Bern(:,i)=fac(i)*(u.^CD{1}(i,1).*v.^CD{1}(i,2).*w.^CD{1}(i,3));
%     Bernu(:,i)=coefu(i)*fac(i)*(u.^CDu(i).*v.^CD{1}(i,2).*w.^CD{1}(i,3));
%     Bernv(:,i)=coefv(i)*fac(i)*(u.^CD{1}(i,1).*v.^CDv(i).*w.^CD{1}(i,3));
%     Bernw(:,i)=coefw(i)*fac(i)*(u.^CD{1}(i,1).*v.^CD{1}(i,2).*w.^CDw(i));
%     Bernuu(:,i)=coefuu(i)*fac(i)*(u.^CDuu(i).*v.^CD{1}(i,2).*w.^CD{1}(i,3));
%     Bernvv(:,i)=coefvv(i)*fac(i)*(u.^CD{1}(i,1).*v.^CDvv(i).*w.^CD{1}(i,3));
%     Bernww(:,i)=coefww(i)*fac(i)*(u.^CD{1}(i,1).*v.^CD{1}(i,2).*w.^CDww(i));
%     Bernuv(:,i)=coefu(i)*coefv(i)*fac(i)*(u.^CDu(i).*v.^CDv(i).*w.^CD{1}(i,3));
%     Bernuw(:,i)=coefu(i)*coefw(i)*fac(i)*(u.^CDu(i).*v.^CD{1}(i,2).*w.^CDw(i));
%     Bernvw(:,i)=coefv(i)*coefw(i)*fac(i)*(u.^CD{1}(i,1).*v.^CDv(i).*w.^CDw(i));
% end

B=bsxfun(@power,u,I').*bsxfun(@power,v,J').*bsxfun(@power,w,K');
Bernu=bsxfun(@power,u,CDu').*bsxfun(@power,v,J').*bsxfun(@power,w,K');
Bernv=bsxfun(@power,u,I').*bsxfun(@power,v,CDv').*bsxfun(@power,w,K');
Bernw=bsxfun(@power,u,I').*bsxfun(@power,v,J').*bsxfun(@power,w,CDw');
Bernuu=bsxfun(@power,u,CDuu').*bsxfun(@power,v,J').*bsxfun(@power,w,K');
Bernvv=bsxfun(@power,u,I').*bsxfun(@power,v,CDvv').*bsxfun(@power,w,K');
Bernww=bsxfun(@power,u,I').*bsxfun(@power,v,J').*bsxfun(@power,w,CDww');
Bernuv=bsxfun(@power,u,CDu').*bsxfun(@power,v,CDv').*bsxfun(@power,w,K');
Bernuw=bsxfun(@power,u,CDu').*bsxfun(@power,v,J').*bsxfun(@power,w,CDw');
Bernvw=bsxfun(@power,u,I').*bsxfun(@power,v,CDv').*bsxfun(@power,w,CDw');

B=bsxfun(@times,B,fac');
Bernu=bsxfun(@times,Bernu,fac'.*coefu');
Bernv=bsxfun(@times,Bernv,fac'.*coefv');
Bernw=bsxfun(@times,Bernw,fac'.*coefw');
Bernuu=bsxfun(@times,Bernuu,fac'.*coefuu');
Bernvv=bsxfun(@times,Bernvv,fac'.*coefvv');
Bernww=bsxfun(@times,Bernww,fac'.*coefww');
Bernuv=bsxfun(@times,Bernuv,fac'.*coefu'.*coefv');
Bernuw=bsxfun(@times,Bernuw,fac'.*coefu'.*coefw');
Bernvw=bsxfun(@times,Bernvw,fac'.*coefv'.*coefw');


%Chain rule back to (U,V)
% first back to the reference triangle
BU1=Bernv-Bernu;
BV1=Bernw-Bernu;
BUU1=Bernvv-2*Bernuv+Bernuu;
BUV1=Bernvw-Bernuw-Bernuv+Bernuu;
BVV1=Bernww-2*Bernuw+Bernuu;
% then back to the input triangle
A=AffineX(Triangle,[[0;0],[1;0],[0;1]]);
M1=JetX(A,1); M2=JetX(A,2);
BU=M1(1,1)*BU1 +M1(1,2)*BV1; 
BV=M1(2,1)*BU1 +M1(2,2)*BV1;
BUU=M2(1,1)*BUU1 +M2(1,2)*BUV1 +M2(1,3)*BVV1 ;
BUV=M2(2,1)*BUU1 +M2(2,2)*BUV1 +M2(2,3)*BVV1 ;
BVV=M2(3,1)*BUU1 +M2(3,2)*BUV1 +M2(3,3)*BVV1 ;

%
% Copyright (c) 2013. Jingmin Chen
%