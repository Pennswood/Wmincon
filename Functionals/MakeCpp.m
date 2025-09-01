% Compile the different C++/mex code in this directory

fprintf(['We assume ''mex'' is properly set up in your Matlab installation;\n' ...
    'it requires a C++ compiler.\n'])
   
Fnames = {'PL/HE_PL' 'PL/A_PL' 'PL/V_PL' ...
    'PL/W_PL_Centroid' 'PL/W_PL_Voronoi' 'PL/W_PL_EffAreaCur' ...
    'PL/W_PL_NormalCur' 'PL/W_PL_Bobenko' ...
    'PL/M_PL_Steiner' 'PL/M_PL_Vertex'};

for i=1:length(Fnames)
    fprintf('\nCompiling %s.cpp...\n',Fnames{i});
    eval(sprintf('mex %s.cpp',Fnames{i}));
end
