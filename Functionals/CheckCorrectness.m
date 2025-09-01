% Create mesh to use to check correctness between matlab, c++, cuda
% versions
g = 2;
cmesh = MakeTriNTorus(g,'Coarse');
for i=1:2, cmesh = TriSubdivision(cmesh,'Loop'); end
% cmesh{1} = cmesh{1} + .05*randn(size(cmesh{1}));
%
% cmesh = MakeTetrahedron(3);
% cmesh{1} = normr(cmesh{1});

%
cmesh = Precompute_PL(cmesh);

% List of PL functionals we are checking
Fnames = {'PL/A_PL' 'PL/V_PL' ...
    'PL/W_PL_Centroid' 'PL/W_PL_Voronoi' ...
    'PL/W_PL_Bobenko' 'PL/W_PL_NormalCur' 'PL/W_PL_EffAreaCur' ...
    'PL/M_PL_Vertex' 'PL/M_PL_Steiner' ...
    'PL/HE_PL'};

% Save matlab, c++, cuda scaler output
scalarOutputMatlab = cell(size(Fnames));
scalarOutputCpp = cell(size(Fnames));
scalarOutputCuda = cell(size(Fnames));

for i=1:length(Fnames)
    fprintf('Checking %s \n',Fnames{i})
    
    % Make PL/A_PL -> A_PL
    func_name = strsplit(Fnames{i},'/');
    func_name = func_name{2};
    
    % get path to function
    fpath = which(func_name);
    
    % Check if a mex file exists and delete so we get matlab result
    if (exist(func_name,'file') == 3)
        delete(fpath);
        which(func_name);
    end
    
    scalarOutputMatlab{i} = feval(func_name,cmesh);
    
    % Now compile cpp code
    eval(sprintf('mex %s.cpp',Fnames{i}));
    scalarOutputCpp{i} = feval(func_name,cmesh);
    
    % Now compile cuda code
    eval(sprintf('mexcuda %s.cu',Fnames{i}));
    which(func_name)
    scalarOutputCuda{i} = feval(func_name,cmesh);
end

% Output table
[['Func' Fnames];['Matlab' scalarOutputMatlab]; ['CPP' scalarOutputCpp ] ; ['CUDA' scalarOutputCuda]]

% Next, check the SS functionals:

mesh = Precompute_SS(cmesh,'Loop',10^-7,10^-7);
Fnames_SS = {'SS/WAVM_SS'};

for i=1:length(Fnames_SS)
    
    func_name = strsplit(Fnames_SS{i},'/');
    func_name = func_name{2};
    
    % Check if a mex file exists and delete so we get matlab result
    if (exist(func_name,'file') == 3)
        delete(fpath);
        which(func_name);
    end
    
    % Call matlab version if its a windows computer
    if (computer == 'PCWIN64') 
        [Wm,Am,Vm,Mm] = feval(func_name,mesh);
    end
    
    % Compile cuda code
    % CUDATOOLKIT_PATH = 'C:\\Program Files\\NVIDIA GPU Computing Toolkit\\CUDA\\v6.5\\lib\\x64'; % TY's gaming laptop
    CUDATOOLKIT_PATH = '/usr/local/cuda/lib64'; 
    eval(sprintf('mexcuda -L"%s" -lcudart -lcublas %s.cu',CUDATOOLKIT_PATH,Fnames_SS{i}));
    [W,A,V,M,~,~,~,~] = feval(func_name,cmesh);
    fprintf('Checking %s \n',Fnames_SS{i})
    [ {'SS/A', 'SS/V', 'SS/W', 'SS/M'}; {A,V,W,M} ]
end




