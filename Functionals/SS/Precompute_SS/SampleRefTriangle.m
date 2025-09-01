function mesh = SampleRefTriangle(N,Triangle)
% SampleRefTriangle – set a uniform triangular grid on a triangle. 
%  Usage
%    mesh = SampleRefTriangle(N,Triangle)
%  Inputs
%    N         sampling size 
%    Triangle  Reference triangle, a 2x3 matrix, optional.
%              Default = [[0;0],[1;0];[0;1]]
%  Outputs
%    mesh      mesh on the reference triangle, 
%              mesh{1}: vertex list
%              mesh{2}: face list

if nargin<2
    Triangle = [0 1 0; 0 0 1];
end
x = [0:1/N:1]';
y = [0:1/N:1]';
Pts = [];
for i = 0:N
    Pts = [Pts; x(1:(N+1)-i),ones(N+1-i,1)*y(i+1)];
end

TRIs = [];
NumPts = size(Pts,1);
for i=0:(N-2)
    for j=0:(N-2-i)
        ll = [i/N, j/N]; lr = [(i+1)/N, j/N];
        ul = [i/N, (j+1)/N]; ur = [(i+1)/N, (j+1)/N];
        D = Pts-repmat(ll,NumPts,1); i1 = find(D(:,1).^2+D(:,2).^2<10*eps);
        D = Pts-repmat(lr,NumPts,1); i2 = find(D(:,1).^2+D(:,2).^2<10*eps);
        D = Pts-repmat(ul,NumPts,1); i3 = find(D(:,1).^2+D(:,2).^2<10*eps);
        D = Pts-repmat(ur,NumPts,1); i4 = find(D(:,1).^2+D(:,2).^2<10*eps);
        TRIs =[TRIs; [i2 i1 i3]; [i2 i3 i4]];
    end
    ll = [i/N, (N-i-1)/N]; lr = [(i+1)/N, (N-i-1)/N];
    ul = [i/N, (N-i)/N];
    D = Pts-repmat(ll,NumPts,1); i1 = find(D(:,1).^2+D(:,2).^2<10*eps);
    D = Pts-repmat(lr,NumPts,1); i2 = find(D(:,1).^2+D(:,2).^2<10*eps);
    D = Pts-repmat(ul,NumPts,1); i3 = find(D(:,1).^2+D(:,2).^2<10*eps);
    TRIs =[TRIs; [i2 i1 i3]];
end

ll = [(N-1)/N, 0]; lr = [1, 0];
ul = [(N-1)/N, 1/N];
D = Pts-repmat(ll,NumPts,1); i1 = find(D(:,1).^2+D(:,2).^2<10*eps);
D = Pts-repmat(lr,NumPts,1); i2 = find(D(:,1).^2+D(:,2).^2<10*eps);
D = Pts-repmat(ul,NumPts,1); i3 = find(D(:,1).^2+D(:,2).^2<10*eps);
TRIs =[TRIs; [i2 i1 i3]];
mesh{1} = Pts;
mesh{2} = TRIs;
[A,b] = AffineX([0 1 0; 0 0 1],Triangle);
mesh{1} = mesh{1}*A'+ repmat(b',NumPts,1);

% 
% Copyright (c) 2012. Jingmin Chen
% 