Fnames = {'SS/WAVM_SS' 'SS/HE_SS' ...
    'PL/HE_PL' 'PL/A_PL' 'PL/V_PL' ...
    'PL/W_PL_Centroid' 'PL/W_PL_Voronoi' 'PL/W_PL_EffAreaCur' ...
    'PL/W_PL_NormalCur' 'PL/W_PL_Bobenko' ...
    'PL/M_PL_Steiner' 'PL/M_PL_Vertex'};

fprintf(['We assume ''mexcuda'' is properly set up in your Matlab installation;\n' ...
    'it requires a C++ compiler and the Nvidia SDK toolkit.\n'])

% user should edit this path, not needed for double.cs.drexel.edu
CUDATOOLKIT_PATH = 'C:\\Program Files\\NVIDIA GPU Computing Toolkit\\CUDA\\v6.5\\lib\\x64'; % TY's gaming laptop

for i=1:length(Fnames)
    fprintf('\nCompiling %s.cu ...\n',Fnames{i});
    eval(sprintf('mexcuda -L"%s" -lcudart -lcublas %s.cu',CUDATOOLKIT_PATH,Fnames{i}));
    %eval(sprintf('mexcuda %s.cu -lcudart -lcublas',Fnames{i}));
end
