function [EI,EdgeOrder]=GetEdgeLists(FL,nv)
% GetEdgeLists -- Get the edge list and edge-face list of a mesh
%  Usage
%    EI=GetEdgeLists(FL,nv)
%  Input
%    FL        face list of a mesh (all n-sided faces), Fxn array, F=#faces
%    nv        number of vertices in the mesh
%  Output
%    EI        cell of length 2,
%                EI{1}: edge list; EI{1}{e}=[v1,v2], v1,v2 are the indices
%                of the vertices forming the edge indexed by e
%                EI{2}: edge->face list; to retrieve the first face of
%                some edge=[v1 v2] (where v1<v2) check EI{2}(v1,v2). For
%                the second face check EI{2}(v2,v1).
% 

[nf,ns]=size(FL); % # faces, # sides per face

EL=[];
EFL=sparse(nv,nv);

for f=1:nf % with each face
    for s=1:ns % and each side
        v=sort([FL(f,s),FL(f,mod(s,ns)+1)]); % get v(1) and v(2)
        % if EFL(v(1),v(2))==0 & EFL(v(2),v(1))==0,
            EL=[EL; v]; % add this edge to the edge list if it wasn't added before
            % end
        if EFL(v(1),v(2))==0 % if there is no first face
            EFL(v(1),v(2)) = f; % set it
        else
            EFL(v(2),v(1)) = f; % otherwise, store a second face
        end
    end
end

[EI{1},EdgeOrder]=unique(EL,'rows'); % get the unqiue edges
EI{2}= EFL;

% 
% Copyright (c) 2005. Matthew Ferrara, Kyle McDonald and Thomas P.Y. Yu
% 