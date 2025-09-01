function [mesh] = Precompute_C2G0(cmesh, errorRegular, errorIrregular)
% mesh: stores all the information that is precomputed

load QC2g0;
load EigVinv_C2g0;

nf = size(cmesh{2},1);
% valence info
VertexValence = cellfun('length',cmesh{3});       % valence of each vertex
valence = unique(sort(VertexValence,'ascend'));   % all possible valences
nvalence = length(valence);          % the number of all different valences

if nvalence == 1
    % genus 1
    FaceInd = cell(1);
    FaceInd{1} = zeros(1,nf);
elseif nvalence == 2
    % genus 0
    FaceInd = cell(1,5);
    FaceInd{1} = zeros(1,nf-48);
else
    disp('This scheme only handles two cases: valence = 3 and valence =6');
    return;
end

%% group faces based on the types
count = 1; % counter of type 0 triangles
IndThreeR = cell(1,nf); %indices of the three ring faces
for face = 1:nf
    [CD,type]=Get2RingData(cmesh,face);
    IndThreeR{face} = CD;
    if type == 0
        FaceInd{1}(count) = face;
        count = count+1;
    elseif type == 1
        FaceInd{2} = [FaceInd{2} face];
    elseif type == 21 %type II(middle)
        FaceInd{3} = [FaceInd{3} face];
    elseif type == 22 %type II(left)
        FaceInd{4} = [FaceInd{4} face];
    elseif type == 23 %type II(right)
        FaceInd{5} = [FaceInd{5} face];
    end
end


%% mesh
% mesh{1}: vertex list, nv x 3
% mesh{2}: face list, nbasis x nf
% mesh{3}: basis list, npts(quadrature pts) x (6*nbasis)
% mesh{4}: quadrature weight list, npts x 1
mesh{1,1} = cmesh{1};
% number of triangle types
nTypes = size(FaceInd,2);
for i = 1:nTypes                 % get the face lists for all types of
    nfi = length(FaceInd{i});
    CD = Get2RingData(cmesh,FaceInd{i}(1));
    nCD = length(CD);
    face = int32(zeros(nCD, nfi));
    for j=1:nfi
        CD = Get2RingData(cmesh,FaceInd{i}(j));
        for k=1:nCD
            face(k,j) = CD(k);
        end
    end
    mesh{2,i} = face;
end

%degrees of the BB polynomials
count=1;
for j=0:7
    for k=7-j:-1:0
        CD_degree(count,:)=[j,7-j-k,k];
        count=count+1;
    end
end

% basis list & quadrature weights
for i = 1:nTypes
    if i == 1 %type 0
        [U, V, quadWeight] = AdaptQuadrature(cmesh, FaceInd{i}(1), 'C2g0', errorRegular);
        %             [U, V, quadWeight] = CoarseQuadraturePts(valence(i));
        %             [U, V, quadWeight] = UniformQuadrature(cmesh, FaceInd{i}(1), 'C2g0', errorRegular);
        [B,BU,BV,BUU,BUV,BVV] = BernPoly(CD_degree,U,V);
        B = B*Q;
        BU = BU*Q;
        BV = BV*Q;
        BUU = BUU*Q;
        BUV = BUV*Q;
        BVV = BVV*Q;
    elseif i == 2 %type I
        %             [U, V, quadWeight] = CoarseQuadraturePts(valence(i));
        [U, V, quadWeight] = AdaptQuadrature(cmesh, FaceInd{i}(1), 'C2g0', errorIrregular);
        [B,BU,BV,BUU,BUV,BVV] = EigFun_TypeI_C2g0(U,V);
        B = B*EigVinv;
        BU = BU*EigVinv;
        BV = BV*EigVinv;
        BUU = BUU*EigVinv;
        BUV = BUV*EigVinv;
        BVV = BVV*EigVinv;
    else %type II
        [U, V, quadWeight] = AdaptQuadrature(cmesh, FaceInd{i}(1), 'C2g0', errorRegular);
        %             [U, V, quadWeight] = UniformQuadrature(cmesh, FaceInd{i}(1), 'C2g0', errorRegular);
        [B,BU,BV,BUU,BUV,BVV] = BasisFun_TypeII_C2g0(U,V,i-2);
    end
    basis = [B BU BV BUU BUV BVV];
    mesh{3,i} = basis;
    mesh{4,i} = quadWeight;
end
