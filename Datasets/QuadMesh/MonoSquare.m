function mesh=MonoSquare;

mesh{1}=[-1 -1
    -1 1
    1 1
    1 -1];

mesh{2}=[1 2 3 4];

% neighbor list
mesh{3}=FindNeighbors(mesh{2},length(mesh{1}));