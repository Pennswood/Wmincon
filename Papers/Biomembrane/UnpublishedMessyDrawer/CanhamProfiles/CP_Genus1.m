scheme='Loop';

cmesh = MakeIrregularTriTorus(5,8,1,3);
% cmesh{1}(25:32,:) = cmesh{1}(25:32,:)*5;
cmesh = TriSubdivision(cmesh,scheme);
% cmesh = MakeIrregularTriTorus(10,16);

v0 = []; % 0.50;
[Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-8,10^-8,'fmincon');
cmesh{1} = Vopt;
