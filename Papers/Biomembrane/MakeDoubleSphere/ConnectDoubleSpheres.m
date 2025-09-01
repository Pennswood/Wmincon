function mesh = ConnectDoubleSpheres(outer, NL)
% ConnectDoubleSpheres -- Connect two spheres
%  Inputs
%    outer      control mesh for the outer sphere with several holes
%    NL         neighbor lists of vertices being removed from outer sphere
%
nv = size(outer{1},1);
% combine vertex list and face list of outer and inner spheres
inner{1} = 0.5*outer{1};
inner{2} = outer{2}(:,[2 1 3])+nv;
mesh{1} = [outer{1}; inner{1}];
mesh{2} = [outer{2}; inner{2}];

nvRemoved = length(NL);
for i = 1:nvRemoved
    valence = length(NL{i});
    for j = 1:valence
        % Cut the rectangle into 2 triangles:
        %
        % k = mod(j,valence)+1;
        % mesh{2} = [mesh{2}; NL{i}(k), NL{i}(j), nv+NL{i}(j)];
        % mesh{2} = [mesh{2}; nv+NL{i}(k), NL{i}(k), nv+NL{i}(j)]; 
        %
        % Cut the rectangle into 4 triangles:
        %
        v1 = NL{i}(j); v3=v1+nv;
        v2 = NL{i}(mod(j,valence)+1); v4=v2+nv;
        mesh{1}(end+1,:) = (mesh{1}(v1,:)+mesh{1}(v2,:)+mesh{1}(v3,:)+mesh{1}(v4,:))/4;
        v = size(mesh{1},1);
        mesh{2} = [mesh{2}; [v v1 v2]];
        mesh{2} = [mesh{2}; [v v3 v1]];
        mesh{2} = [mesh{2}; [v v4 v3]];
        mesh{2} = [mesh{2}; [v v2 v4]];
    end
end
