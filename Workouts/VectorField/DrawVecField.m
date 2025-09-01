function DrawVecField(mesh)

VL=mesh{1}; FL=mesh{2}; NL=mesh{3}; VecFieldL=mesh{4};
nv = size(VL,1);
vecfield = zeros(nv,3);
for v = 1:nv
    NLv = NL{v};
    if length(NLv) == 6   % ordinar vertex
        pv = [VL(v,:); VL(NLv',:)];
        ev = [1, -1,  0,  1,  0,  0,  0; ...
                1, -3,  0,  5,  1,  1,  1; ...
                1, -4, -1,  0,  1,  0,  0; ...
                1, -2, -1, -2,  0,  0,  0; ...
                1,  1,  0,  1,  0,  0,  0; ...
                1,  2,  1, -2,  0,  0,  0; ...
                1,  0,  1,  0,  0,  1,  0];
        t1 = ev\pv;
        t1 = t1(1,:);
        t1 = t1/norm(t1);    % unit tangent vector in the 1st direction in R^3
        
        pv = [pv(1,:); pv(3:7,:); pv(2,:)];
        t2 = ev\pv;
        t2 = t2(1,:);
        t2 = t2/norm(t2);   % % unit tangent vector in the 2nd direction in R^3
        
        vecfield(v,:) =VecFieldL(v,1)*t1 + VecFieldL(v,2)*t2;
        %vecfield(v,:) =VecFieldL(v,2)*t2;
    else
        vecfield(v,:) = ConvertTo3D_extradinary(v);
    end
end

% r = floor(rand(1,1)*nv);
% plot3(VL(r,1),VL(r,2),VL(r,3),'r*');
% arrow(VL(r,:), VL(r,:)+vecfield(r,:), 'Length', 10,'TipAngle',10,'EdgeColor','r','FaceColor','r');
arrow(VL, VL+vecfield, 'Length', 5,'TipAngle',10,'EdgeColor','r','FaceColor','r');