function mesh = MakeDoubleSphere(outer, vertices)

[trimmedOuter, NL] = RemoveVertices(outer, vertices);
mesh = ConnectDoubleSpheres(trimmedOuter,NL);
mesh = OrientMesh(mesh);
mesh{3} = FindNeighbors(mesh{2}, size(mesh{1},1));


