function mesh=MakeDoubleSphereGenus3_coarse()

% outer = MakeTriCarousel(3);
% outer = TriSubdivision(outer, 'MidPoint');
% outer = TriSubdivision(outer, 'MidPoint');
% outer{1} = normr(outer{1});
% mesh = MakeDoubleSphere(outer, [1 2 3 4]);

outer = MakeTriCoarseTwoTetrahedrons;
outer{1} = 2*normr(outer{1});
mesh = MakeDoubleSphere(outer, [1,2,3,4]);
