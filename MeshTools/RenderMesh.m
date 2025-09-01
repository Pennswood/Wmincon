function RenderMesh(Mesh, mode, extra)
% RenderMesh -- render a mesh
%  Usage
%    RenderMesh(Mesh, mode [, extra])
%  Inputs
%    Mesh      input mesh, mesh{1} - vertex list, mesh{2} - face list
%    mode      render mode
%               0 or 10: wireframe
%               1: lighted surface
%               2: color coded surface
%    extra      In mode 0, extra=1 activates the topographic style 
%               In mode 2, specifies the color to each vertex
%  Outputs
%    nil
% 

if nargin<2, mode=0; end
if nargin<3, extra=0; end

EmbeddingSpaceDim = size(Mesh{1},2); % typically 2 or 3

if EmbeddingSpaceDim==3
    X = Mesh{1}(:,1,1);
    Y = Mesh{1}(:,2,1);
    Z = Mesh{1}(:,3,1);
elseif EmbeddingSpaceDim==2
    X = Mesh{1}(:,1,1);
    Y = Mesh{1}(:,2,1);
    Z = zeros(size(Mesh{1},1),1);
else
    error('Data dimension has to be 2 or 3.');
end

% Matlab's trisurf() is more powerful than it sounds, it can be used to
% display any polgonal mesh.

if mode == 0 || mode==10 % wireframe mode
    if mode==10
        trisurf(Mesh{2},X,Y,Z,'FaceAlpha',0.0,'EdgeAlpha',0.3);
    elseif mode==0
        if rand<0.2
            fprintf(['Friendly reminder: The wireframe can be displayed '...
                'more transparently in B/W by setting mode=10.\n']);
        end
        trisurf(Mesh{2},X,Y,Z,'LineWidth',1,'EdgeColor','interp', ...
            'FaceColor','white','FaceAlpha',.8);
    end
    if extra
        for i=1:size(Mesh{1})
            cmenu=uicontextmenu;
            uimenu(cmenu,'Label',num2str(i));
            uimenu(cmenu,'Label',mat2str(Mesh{3}{i}));
            uimenu(cmenu,'Label',mat2str([Mesh{1}(i,:)]));
            text(X(i),Y(i),Z(i),' ',...
                'FontSize',14,...
                'FontWeight','bold',...
                'UIContextMenu',cmenu);
        end
    end
    grid off;
    axis off;
elseif mode == 1
    trisurf(Mesh{2},X,Y,Z,...
        'FaceColor', [1, 0, 0],  'EdgeAlpha', 0, 'FaceLighting', 'phong', 'BackFaceLighting', 'reverselit');
    light('Position',[0 0 3], 'Style', 'local', 'Color',[1 1 0]);
    light('Position',[-2 -3 .8], 'Style', 'local', 'Color',[0.2 0.7 0.7]); 
elseif mode == 2
    trisurf(Mesh{2},X,Y,Z, extra);
    shading interp,
    colorbar
end

axis off;
axis equal;
if EmbeddingSpaceDim==2, view([0 90]); end % top down

% 
% Copyright (c) 2004-5. Kyle McDonald, Yonggang Xue and Thomas P.Y. Yu
% 