function [mesh,orientable] = OrientMesh(mesh,fcurrent)
% OrientMesh -- Orient the faces of a mesh, if the mesh is orientable
%  Usage
%    omesh = OrientMesh(mesh)
%  Input
%    mesh         mesh to be oriented
%                  mesh{1}: vertex list
%                  mesh{2}: face list
%  Output
%    omesh       oriented mesh
%                  omesh{1}: same as mesh{1}
%                  omesh{2}: face list, all faces are listed in a consistent
%                            order. If the surface is non-orientable, a
%                            warning will be printed.
%  Example:
%      mesh = MakeTriTorus(20,40,1); RenderMesh(mesh,1);
%      mesh = OrientMesh(mesh); figure, RenderMesh(mesh,1);
% 

persistent VL FL NumSides
persistent EFL
persistent fmark ORIENTABLE

if nargin==1, fcurrent=1; end
if isempty(VL) % empty if calling OrientMesh() the first time
               % (we shall call OrientMesh() recursively)  
    VL=mesh{1}; FL=mesh{2};
    nv=length(VL); nf=length(FL);
    Elists = GetEdgeLists(FL,nv);
    EFL = Elists{2};
    clear Elists
    NumSides = length(FL(1,:)); % # of sides in a face
    fmark = zeros(nf,1); 
    set(0,'RecursionLimit',nf+1)
end

orientable=1; % We still think we can orient the surface.
    
v=FL(fcurrent,:); % the face that was just oriented, whose boundary we are tracing.
fmark(fcurrent) = 1; % now face fcurrent has been visited, mark it.

DEBUG=1;
if DEBUG % draw this current face          
    P =VL(FL(fcurrent,:),:);
    DrawOrientedTriangle(P(1,:),P(2,:),P(3,:)), drawnow
end

% Perform "Depth First Orientation Surgery" on the mesh
for i = 1:NumSides % For each edge
    if ~orientable, return, end
    e = sort([v(i),v(mod(i+1,NumSides)+1)]); 
    if (EFL(e(2),e(1))~=0) % meaning that there is another face attached to e 
        % Want fn to index the other face.
        fn = setdiff( [EFL(e(1),e(2)), EFL(e(2),e(1))], fcurrent );
        vfn = FL(fn,:);
        [FL(fn,:),changed]=FixOrientation(vfn,v,e);
        if fmark(fn)==0 % Check to see if the face (fn) has been visited
            [mesh,orientable]=OrientMesh(mesh,fn);
        else
            if changed == 1
                orientable=0;
                error('The input mesh is non-orientable.')
                return;
            end
        end
    end 
end
mesh{2}=FL;

function [vfn,changed]=FixOrientation(vfn,v,e)
n = length(v);
vfnp = [vfn, vfn(1)];
vp = [v, v(1)]; %, e

e_in_vfn = 0; e_in_v = 0;
for i=1:n
    e_in_vfn = e_in_vfn + (sum(abs(vfnp(i:(i+1))-e))==0);
    e_in_v   = e_in_v   + (sum(abs(vp(i:(i+1))-e))==0);
end

if e_in_vfn == e_in_v
    vfn=fliplr(vfn); changed=1;
else
    changed=0;
end

% 
% Copyright (c) 2005. Thomas P.Y. Yu and Matthew Ferrara
% 
