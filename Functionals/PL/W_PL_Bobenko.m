function [W,dW] = W_PL_Bobenko(cmesh)

V = cmesh{1};
F = cmesh{2};
NL = cmesh{3};
EI = cmesh{4};
numEdges = length(EI{1});
numVerts = length(V);
numFaces = length(F);

sumbeta = 0;
euler = numVerts - numEdges + numFaces;
dW = zeros(numVerts,3);

for i = 1:numEdges
    edge = EI{1}(i,:);
    V1 = edge(1);
    V2 = edge(2);
    val = length(NL{V1});
    if find(NL{V1}==V2)<=val-1, V3 = NL{V1}(find(NL{V1} == V2)+1);
    else
        V3 = NL{V1}(1);
    end
    if find(NL{V1}==V2)>1, V4 = NL{V1}(find(NL{V1} == V2)-1);
    else
        V4 = NL{V1}(val);
    end
    v1 = V(V1,:);
    v2 = V(V2,:);
    v3 = V(V3,:);
    v4 = V(V4,:);
    a = v2-v3; A = a./norm(a);
    b = v4-v2; B = b./norm(b);
    c = v1-v4; C = c./norm(c);
    d = v3-v1; D = d./norm(d);
     
    cosbeta = dot(A,C)*dot(B,D)-dot(A,B)*dot(C,D)-dot(B,C)*dot(D,A);
    beta = real(acos(cosbeta));
    sumbeta = sumbeta + beta;
    
    dWV3 = dBeta(v1,v2,v3,v4,cosbeta,beta);
    dWV4 = dBeta(v2,v1,v4,v3,cosbeta,beta);
    dWV1 = dBeta(v4,v3,v1,v2,cosbeta,beta);
    dWV2 = dBeta(v3,v4,v2,v1,cosbeta,beta);
    
    dW(V1,:) = dW(V1,:)+dWV1;
    dW(V2,:) = dW(V2,:)+dWV2;
    dW(V3,:) = dW(V3,:)+dWV3;
    dW(V4,:) = dW(V4,:)+dWV4;
end
W = sumbeta - pi*numVerts + 2*pi*euler;
end

function dWV = dBeta(v1,v2,v3,v4,cosbeta,beta)
A = (v2-v3)./norm(v2-v3);
B = (v4-v2)./norm(v4-v2);
C = (v1-v4)./norm(v1-v4);
D = (v3-v1)./norm(v3-v1);

dWV = ((cosbeta/norm(v2-v3)-dot(B,C)/norm(v3-v1))*A+(dot(A,C)/norm(v3-v1)...
    +dot(C,D)/norm(v2-v3))*B-(dot(B,D)/norm(v2-v3)+dot(A,B)/norm(v3-v1))*C...
    -(cosbeta/norm(v3-v1)-dot(B,C)/norm(v2-v3))*D)./-sin(beta);
end