function mesh = MakeDoubleSphereS4()
outer = MakeTetrahedron(2);
outer{1} = 2*normr(outer{1});
mesh = MakeDoubleSphere(outer, [1,2,3,4]);