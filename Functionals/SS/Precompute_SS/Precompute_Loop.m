function [mesh] = Precompute_Loop(cmesh, errorRegular, errorIrregular)
% mesh: stores all the information that is precomputed

load QLoop;
[valence, faceInd] = FaceValence(cmesh);
nvalence = length(valence);

%% mesh 
% mesh{1}: vertex list, nv x 3
% mesh{2}: face list, nbasis x nf
% mesh{3}: basis list, npts(quadrature pts) x (6*nbasis)
% mesh{4}: quadrature weight list, npts x 1
mesh = cell(4,nvalence);
mesh{1,1} = cmesh{1};
for i = 1:nvalence % find faces with valence(i)
    nf = length(faceInd{i});
    face = int32(zeros(valence(i)+6,nf));
    for j=1:nf
        C1 = Get1RingData(cmesh,faceInd{i}(j));
        for k=1:valence(i)+6
            face(k,j) = C1(k);
        end
    end
    mesh{2,i} = face;
end

for i=1:length(valence)
    if(valence(i)==6)
        CD_degree = BaryIndices(4);
        [U, V, quadWeight] = AdaptQuadrature(cmesh, faceInd{i}(1), 'Loop', errorRegular);
        [B,BU,BV,BUU,BUV,BVV] = BernPoly(CD_degree,U, V);
        B = B*Q;
        BU = BU*Q;
        BV = BV*Q;
        BUU = BUU*Q;
        BUV = BUV*Q;
        BVV = BVV*Q;
    else
        [U, V, quadWeight] = AdaptQuadrature(cmesh, faceInd{i}(1), 'Loop', errorIrregular); 
        [B,BU,BV,BUU,BUV,BVV] = EigFun(U,V, valence(i));
        [~, ~, invEigV] = getEig(valence(i));
        B = B*invEigV;
        BU = BU*invEigV;
        BV = BV*invEigV;
        BUU = BUU*invEigV;
        BUV = BUV*invEigV;
        BVV = BVV*invEigV;
    end
    basis = [B BU BV BUU BUV BVV];
    mesh{3,i} = basis;
    mesh{4,i} = quadWeight;
end

function [valence, faceInd] = FaceValence(cmesh)
% valence info
VertexValence = cellfun('length',cmesh{3});       % valence of each vertex
valence = unique(sort(VertexValence,'ascend'));   % all possible valences
nvalence = length(valence);          % the number of different valences
% indices of the faces of given valences
for i = 1:nvalence
    faceInd{i} = find(VertexValence(cmesh{2}(:,1)) == valence(i)); 
    % This assumes the irregular vertex is always the first listed vertex in a face
end

%
% Copyright (c) 2014. Jingmin Chen
%           