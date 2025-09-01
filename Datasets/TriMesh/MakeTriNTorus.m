function cmesh=MakeTriNTorus(n,mode)
% MakeTriNTorus -- make a triangular mesh of an N-hole torus
%  Usage
%    mesh = MakeTriNTorus(g[,mode])
%  Inputs    
%    g       genus(=number of holes) of the torus
%    mode    one of 'Coarse', 'Orginal', 'LowValence'
%            optional, default: 'Coarse'
%  Outputs
%    mesh    mesh{1}: vertex list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

if nargin==1
    mode = 'Coarse';
end

if strcmp(mode,'Original')
    firstPoints=[0 0 0; 0 1 0; 0 1 1; 0 0 1];
    %
    points=[1/6 .5 1/6; 1/6 .5 5/6;
        1/3 1/3 1/3; 1/3 2/3 1/3; 1/3 2/3 2/3; 1/3 1/3 2/3; 1/3 .5 .5;
        .5 1/6 1/6; .5 5/6 1/6; .5 5/6 5/6; .5 1/6 5/6; .5 0 .5; .5 1/3 .5; 
        .5 2/3 .5; .5 1 .5;
        2/3 1/3 1/3; 2/3 2/3 1/3; 2/3 2/3 2/3; 2/3 1/3 2/3; 2/3 .5 .5;
        5/6 .5 1/6; 5/6 .5 5/6;
        1 0 0; 1 1 0; 1 1 1; 1 0 1;];
    %
    pointsFaceList=[4 10 6; 4 6 3; 3 6 9; 6 10 9;
        4 15 10; 4 30 15; 30 23 15; 23 10 15;
        23 30 26; 26 30 29; 26 29 22; 23 26 22;
        22 29 14; 29 3 14; 3 9 14; 9 22 14;
        11 9 10; 11 10 7; 8 11 7; 9 11 8;
        7 17 20; 20 17 23; 10 23 17; 7 10 17;
        24 21 20; 24 22 21; 24 23 22; 20 23 24;
        18 8 21; 18 9 8; 22 9 18; 22 18 21;
        2 5 1; 8 7 5; 7 1 5; 1 7 12; 12 7 20;
        1 12 27; 27 12 20; 27 20 25; 25 20 21;
        27 25 28; 28 25 21; 28 21 13; 21 8 13;
        28 13 2; 2 13 8; 2 8 5;
        28 2 19; 2 3 19; 29 19 3; 28 19 29;
        16 1 27; 16 4 1; 30 4 16; 30 16 27];
    
    vertexList=[];
    faceList=[];
    newPoints=points;
    %
    for i=1:n
        newPoints(:,1)=points(:,1)+(i-1);
        newFaceList=pointsFaceList+26*(i-1);
        vertexList=[vertexList;newPoints];
        faceList=[faceList;newFaceList];
    end
    cmesh{1}=[firstPoints;vertexList; 0 .5 .5; n .5 .5];
    %locations of midpoints for first/last faces
    lMP=size(cmesh{1},1); %lastMidpoint
    fMP=lMP-1; %firstMidpoint
    firstFace=[1,fMP,2; 2 fMP 3; 3 fMP 4; fMP 1 4];
    lpTR=fMP-1; lpTL=lpTR-1; lpBL=lpTL-1; lpBR=lpBL-1;
    lastFace=[lpBL, lMP, lpBR; lMP lpTR lpBR; lpTL lpTR lMP; lpBL lpTL lMP];
    %
    cmesh{2}=[firstFace;faceList;lastFace];
elseif strcmp(mode,'LowValence')
    %%
    nPts = 24;
    leftVL = [0 0 1; 0 0 1/2; 0 0 0; 1/2 0 1; 1/2 0 0; 1 0 1; 1 0 1/2; 1 0 0];
    topVL = [1/4 1/4 1; 3/4 1/4 1; 0 1/2 1; 1 1/2 1; 1/4 3/4 1; 3/4 3/4 1];
    nTop = size(topVL,1);
    bottomVL = [topVL(:,1:2) zeros(nTop,1)];
    InnerVL = [1/2 1/4 1/2; 3/4 1/2 1/2; 1/2 3/4 1/2; 1/4 1/2 1/2];
    leftFL = [1 2 4; 2 7 4; 2 3 5; 2 5 7; 5 8 7; 4 7 6];
    topFL = [1 4 9; 4 10 9; 4 6 10; 6 12 10; 12 14 10; 12 6+nPts 14;
        14 6+nPts 4+nPts; 14 4+nPts 13; 13 4+nPts 1+nPts;
        13 1+nPts 11; 9 13 11; 1 9 11];
    bottomFL = [ 3 17 15; 3 15 5; 5 15 16; 8 5 16; 8 16 18; 18 16 20;
        18 20 8+nPts; 8+nPts  20 5+nPts; 20 19 5+nPts; 5+nPts 19 3+nPts;
        19 17 3+nPts; 15 17 19];
    frontFL = [6 7 12; 7 7+nPts 12; 7 18 7+nPts; 7 8 18; 18 8+nPts 7+nPts;
        7+nPts 6+nPts 12];
    backFL = [2 1 11; 2 11 2+nPts; 2 2+nPts 17; 3 2 17; 3+nPts 17 2+nPts;
        2+nPts 11 1+nPts];
    InnerleftFL = [9 10 21; 9 21 15; 15 21 16; 21 10 16];
    InnerfrontFL = [10 22 16; 16 22 20; 22 14 20; 10 14 22];
    InnerrightFL = [14 23 20; 19 20 23; 13 19 23; 14 13 23];
    InnerbackFL = [9 15 24; 15 19 24; 13 24 19; 13 9 24];
    
    % vertex list and face list for one box
    VL = [leftVL; topVL; bottomVL; InnerVL];
    FL = [topFL; bottomFL; frontFL; backFL; InnerleftFL; InnerfrontFL; ...
        InnerrightFL; InnerbackFL];
    
    % mesh for n-hole boxes
    cmesh{1} = [];
    cmesh{2} = [];
    for i=1:n
        cmesh{1} = [cmesh{1}; VL + ones(nPts,1)*[0 i-1 0]];
        cmesh{2} = [cmesh{2}; FL + nPts*(i-1)];
    end
    cmesh{1} = [cmesh{1}; leftVL + ones(8,1)*[0 n 0]];
    lastFL = [1 4 2; 2 4 7; 2 5 3; 2 7 5; 5 7 8; 4 6 7];
    cmesh{2} = [leftFL; cmesh{2}; lastFL + nPts*n];
    % translate so that it centers at (0,0,0)
    cmesh{1} = bsxfun(@minus, cmesh{1}, [.5, n/2, .5]);
elseif strcmp(mode,'Coarse')
    % This version has the least number of vertices among the three versions.
    %
    %% Vertices and faces of the first unit box (except the ones on the right most face)
    % number of vertices
    nPts = 12;
    % vertices on the left most face
    leftVL = [0 0 1; 0 0 0; 1 0 1; 1 0 0];
    % vertices on the top face of a unit box
    topVL = [1/4 1/4 1; 3/4 1/4 1; 1/4 3/4 1; 3/4 3/4 1];
    % vertices on the bottom face of a unit box
    bottomVL = topVL;
    bottomVL(:,3) = 0;
    %
    % faces
    leftFL = [1 2 3; 2 4 3];
    topFL = [1 3 6;1 6 5; 3 8 6; 3 3+nPts 8; 8 3+nPts 7; 7 3+nPts 1+nPts;
        5 7 1+nPts; 5 1+nPts 1];
    bottomFL = [2 10 4; 2 9 10; 4 10 12; 4 12 4+nPts; 12 11 4+nPts;
        11 2+nPts 4+nPts; 9 2+nPts 11; 9 2 2+nPts];
    frontFL = [4 3+nPts 3; 4+nPts 3+nPts 4];
    backFL = [2 1 1+nPts; 1+nPts 2+nPts 2];
    innerFL = [5 6 9; 6 10 9; 6 8 10; 8 12 10; 8 7 12; 7 11 12; 5 9 11;
        5 11 7];
    % vertex list and face list for one box
    VL = [leftVL; topVL; bottomVL];
    FL = [topFL; bottomFL; frontFL; backFL; innerFL];
    % mesh for n-hole boxes
    cmesh{1} = [];
    cmesh{2} = [];
    for i=1:n
        cmesh{1} = [cmesh{1}; VL + ones(nPts,1)*[0 i-1 0]];
        cmesh{2} = [cmesh{2}; FL + nPts*(i-1)];
    end
    cmesh{1} = [cmesh{1}; leftVL + ones(4,1)*[0 n 0]];
    lastFL = [1 3 2; 2 3 4];
    cmesh{2} = [leftFL; cmesh{2}; lastFL + nPts*n];
    % translate so that it centers at (0,0,0)
    cmesh{1} = bsxfun(@minus, cmesh{1}, [.5, n/2, .5]);
else
    error('mode must be one of ''Coarse'', ''Orginal'', ''LowValence''');
end

cmesh{3} = FindNeighbors(cmesh{2},size(cmesh{1},1));

% 
% Copyright (c) 2015. Jingmin Chen, Andrew Zigerelli and Thomas Yu
% 