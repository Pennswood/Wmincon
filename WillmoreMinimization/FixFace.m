function [V,VarInds,FixInds,FixEntries]=FixFace(V,I,mode)
if mode==6
    % translate and rotate the vertices in V so that
    % V(I(1),:)=[0 0 0]
    % V(I(2),:)=[* 0 0]
    % V(I(3),:)=[* * 0]
    % This removes 6 degrees of freedom in V.
    V = bsxfun(@minus, V, V(I(1),:));
    v=V(I(2),:);
    v=v/norm(v);
    w=cross(v,V(I(3),:));
    w=w/norm(w);
    R=[v' cross(w',v') w'];
    V=V*R;
    m=size(V,1);
    FixInds = [I(1)+(0:2)*m, I(2)+(1:2)*m, I(3)+2*m]';
    VarInds = setdiff((1:length(V(:)))',FixInds);
    FixEntries = [0 0 0 0 0 0];
elseif mode==7
    % translate, scale and rotate the vertices in V so that
    % V(I(1),:)=[0 0 0]
    % V(I(2),:)=[1 0 0]
    % V(I(3),:)=[* * 0]
    % This removes 7 degrees of freedom in V.
    V = bsxfun(@minus, V, V(I(1),:));
    len = norm(V(I(2),:));
    V = bsxfun(@rdivide,V,len);
    v=V(I(2),:);
    w=cross(v,V(I(3),:));
    w=w/norm(w);
    R=[v' cross(w',v') w'];
    V=V*R;
    m=size(V,1);
    FixInds = [I(1)+(0:2)*m, I(2)+(0:2)*m, I(3)+2*m]';
    VarInds = setdiff((1:length(V(:)))',FixInds);
    FixEntries = [0 0 0 1 0 0 0];
end
end
%
% Copyright (c) 2017 Thomas Yu
%