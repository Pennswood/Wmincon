function curvatures = ComputeDiscreteCurvatures(trimesh)
% ComputeDiscreteCurvatures -- Compute the discrete curvatures of the vertices
%                              of a triangle mesh
%  Usage
%    curvatures = ComputeDiscreteCurvatures(trimesh)
%  Inputs
%    trimesh      cell of length 3,
%                  trimesh{1}: vertex list, Vx3 array, V = #vertices
%                  trimesh{2}: face list, Fx3 array, F = # faces
%                  trimesh{3}: neighbor lists     
%   Outputs
%    curvatures   discrete Mean and Gaussian curvatures of each vertex, Vx2 array
% 
%   Reference
%    Discrete Differential-Geometry Operators for Triangulated 2-Manifolds, by
%    Mark Meyer, Mathieu Desbrun, Peter Schröder and Alan H. Barr, VisMath 2002
%

[edgelengths,EI] = ComputeLengths(trimesh);
EL=EI{1}; % get edge list
% ne=length(EL); % number of edges
JL=trimesh{1}; FL=trimesh{2}; NL=trimesh{3};
nv=length(JL); nf=length(FL); ns=size(FL,2);

bvertices = FindBoundaryVertices(trimesh); % boundary vertices

% loop through the faces, 
% partially computing the curvatures along the way
% cuvature = Vx3 matrix = [Amixed,vector norms,sum(thetas)]
curvatures =zeros(nv,3);
vect=zeros(nv,3);
for f=1:nf
    v1=FL(f,1);v2=FL(f,2);v3=FL(f,3);
    ind=sort([v1,v2]); l1 = edgelengths(ind(1),ind(2)); 
    ind=sort([v2,v3]); l2 = edgelengths(ind(1),ind(2));
    ind=sort([v1,v3]); l3 = edgelengths(ind(1),ind(2));
    
    theta1 = acos((-l2^2 +l3^2 +l1^2)/(2*l3*l1));
    theta2 = acos((-l3^2 +l2^2 +l1^2)/(2*l1*l2));
    theta3 = acos((-l1^2 +l2^2 +l3^2)/(2*l3*l2));
    
    curvatures(v1,1)=curvatures(v1,1)+area(theta1,theta2,theta3,l1,l2,l3);
    curvatures(v2,1)=curvatures(v2,1)+area(theta2,theta3,theta1,l2,l3,l1);
    curvatures(v3,1)=curvatures(v3,1)+area(theta3,theta1,theta2,l3,l1,l2);
    
    V1=JL(v1,:,1);V2=JL(v2,:,1);V3=JL(v3,:,1);
    vect(v1,:)=vect(v1,:)+cot(theta2)*(V1-V3)+cot(theta3)*(V1-V2);
    vect(v2,:)=vect(v2,:)+cot(theta1)*(V2-V3)+cot(theta3)*(V2-V1);
    vect(v3,:)=vect(v3,:)+cot(theta1)*(V3-V2)+cot(theta2)*(V3-V1);

    curvatures(v1,3)=curvatures(v1,3)+theta1;
    curvatures(v2,3)=curvatures(v2,3)+theta2;
    curvatures(v3,3)=curvatures(v3,3)+theta3;
end

curvatures(:,2) = (vect(:,1).^2+vect(:,2).^2+vect(:,3).^2).^(1/2);
curvatures(:,2) = curvatures(:,2)./(curvatures(:,1).*4);    %Discrete Mean Curvatures

curvatures(:,3) = (2*pi - curvatures(:,3))./curvatures(:,1); %Discrete Gaussian Curvatures
curvatures = [curvatures(:,2) curvatures(:,3)];             %curvatures = [Kh,Kg]

% Now fix the cuvatures at the boundary vertices
% set them to be the average of the curvatures at
% their neighboring interior vertices
for v = bvertices,
    NL = trimesh{3}{v}; % neighbor list of v
    valence = length(NL);
    if valence == 2, % a corner
        warning('Encounter a corner vertex.')
    else
        interior_neighbors = setdiff(NL,bvertices);
        curvatures(v,:)=[0 0];
        for q = interior_neighbors, 
            curvatures(v,:)=curvatures(v,:)+curvatures(q,:);
        end
        curvatures(v,:)=curvatures(v,:)/length(interior_neighbors);
    end
end

%% aux
function area = area(theta1,theta2,theta3,l1,l2,l3)
%Input: Three angles of a triangle, T, and their associated lengths:
%               theta1 = the angle at which we are calculating the curvature.
%                     l2 
%                  t3 -- t2
%                   \    /
%                 l3 \  / l1
%                     t1
%Output:         area of the region is given in one of three ways:
%                   If the triangle is non-obtuse, we compute its voronoi region at the angle theta1.
%                   If the angle at xi is obtuse, we use Area(T)/2 
%                   If the angle at xi is non-obtuse, we use Area(T)/4
%

if ((theta1<=(pi/2))&(theta2<=(pi/2))&(theta3<=(pi/2))) %If T is non-obtuse, compute Voronoi region.
    area = (l1^2*cot(theta3)+l3^2*cot(theta2))/8;
else    %Voronoi region method inappropriate
    a=l1; b=l2; c=l3;
    s=(a+b+c)/2;
    area=sqrt(s*(s-a)*(s-b)*(s-c)); % Heron's formula
    if theta1>pi/2 % If the angle at x is obtuse  
        area = area/2;
    else
        area = area/4;
    end
end

% 
% Copyright (c) 2005. Matthew Ferrara and Thomas P.Y. Yu
% 