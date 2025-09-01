% Consistency

N=10;
% t = MakeIcosahedron;
% t = MakeTetrahedron(0);
% t = MakeOctahedron();
for k=1:N
    % t = TriSubdivision(t,'MidPoint'); t{1} = normr(t{1});
    % t = Precompute_PL(t);
    t = Precompute_PL(MakeRandomTriSphere(k*1000));
    % mesh = TriSubdivision(mesh,'MidPoint');
    % t = Precompute_PL(mesh); t{1} = normr(t{1}); % t{2} = convhulln(t{1}); 
    % t = Precompute_PL(t);
    % t = MakeTriTorus(k*5, k*8);
    % t = Precompute_PL(MakeTriTorus_Modified(k*5, k*8));
    % t = Precompute_PL(MakeIrregularTriTorus(k*5, k*8));
    % t = Precompute_PL(MakeTriTorus(k*5, k*8));
    WBobenko(k) = W_PL_Bobenko(t);
    WCentroid(k) = W_PL_Centroid(t);
    WVoronoi(k) = W_PL_Voronoi(t);
    WEffAreaCur(k) = W_PL_EffAreaCur(t);
    WNormalCur(k) = W_PL_NormalCur(t);
%     MVertex(k) = M_PL_Vertex(Precompute_PL(t));
%     MEdge(k) = M_PL_Steiner(Precompute_PL(t));
end
%
figure
WClifford = 4*pi; % 2*pi^2;
plot([1,N],[WClifford,WClifford],'--','LineWidth',2), hold on
%
p1=plot(1:N, WBobenko);
p2=plot(1:N,WCentroid);
p3=plot(1:N,WVoronoi);
p4=plot(1:N,WEffAreaCur);
p5=plot(1:N,WNormalCur);
legend([p1,p2,p3,p4,p5],'Bobenko','Centroid','Voronoi','EffAreaCur','NormalCur')

% q1=plot(1:N,MVertex,'r'); hold on
% q2=plot(1:N,MEdge,'b');
% legend([q1,q2],'$M_{\rm vertex}$','$M_{\rm edge}$')

