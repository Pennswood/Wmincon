function mesh=TriSubdivisionDemo(schemeName)

Namelist = '> Create mesh:\n   1:=tetrahedron   2:=torus   3:=octahedron  4:=k6 plane\n  5:=mechanical    6:=venus   7:=mannequin   8:=Mobius Strip \n 9:=Ring 10:=X3 11:=icosahedron\n';
c = input(Namelist);

if c==1, 
    cmesh = MakeTetrahedron;
    cmesh=TriSubdivision(TriSubdivision(TriSubdivision(cmesh,'MidPoint'),'MidPoint'),'MidPoint');
    for k=1:size(cmesh{1},1), cmesh{1}(k,:)=cmesh{1}(k,:)/norm(cmesh{1}(k,:)); end
elseif c==2, 
    m = input('> Please specify the sampling size of torus m and n:\n    m=');
    n = input('    n=');
    if m<3 | n<3, error('m and n should be numbers >= 3'); end,
    cmesh = MakeIrregularTriTorus(m,n);
elseif c==3,
    cmesh = MakeOctahedron;
elseif c==4, 
    m = input('> Please specify the sampling size of k6 plane m and n:\n    m=');
    n = input('    n=');
    cmesh = MakeK6Plane(m,n);
elseif c==5, 
    cmesh = Mechanical;
elseif c==6, 
    cmesh = Venus;
elseif c==7, 
    cmesh = Mannequin;
elseif c==8, 
    m = input('> Please specify the sampling size of Mobius Strip m and n (suggestion: m=20, n=8):\n    m=');
    n = input('    n=');
    cmesh = MakeTriMobius(m,n,0);
elseif c==9, 
    m = input('> Please specify the sampling size of ring m and n:\n    m=');
    n = input('    n=');
    cmesh = MakeTriRing(m,n,0); 
elseif c==10,
    cmesh = X3;
elseif c==11,
    cmesh = MakeIcosahedron;
else 
    error('Not a valid choice');
end

% Build adjacency lists if it is not provided
if length(cmesh)<3,
    nv=size(cmesh{1},1);
    cmesh{3}=FindNeighbors(cmesh{2},nv);
end

NumSubdivision=input('> choose the number of subdivision steps: ');

tic,
mesh = cmesh;
figure, RenderMesh(mesh,0);
for i=1:NumSubdivision,
    mesh=TriSubdivision(mesh,schemeName);
    figure, RenderMesh(mesh,0);
end
figure, RenderMesh(mesh,1)
toc,
