function t = MakeQuadTorus(m,n,jetorder)
% MakeQuadTorus -- make a quadrilaterial mesh out of a torus
%  Usage
%    mesh = MakeQuadTorus(m,n[,r])
%  Inputs    
%    m       number of vertices in the `small circle' direction
%    n       number of vertices in the `big circle' direction
%    r       desired order of jet data, default = 0 
%              (i.e. just vertex positions)
%  Outputs
%    mesh    mesh{1}: order 0 jet (i.e. vertex position) list
%            mesh{2}: face list
%            mesh{3}: neighbor list
%

if nargin==2, jetorder=0; end

R=3; r=1;
du = (2*pi/m); dv = (2*pi/n);
t{1}=[]; t{2}=[]; t{3}=[];

for i=1:m
    for j=1:n
        % faces/neighbors (topology)
        cb=((i-1)*n);
        cv=cb+j;
        mjn=mod(j,n); mn=m*n;
        t{2}=[t{2};...
                cb+j,...                  % |_
                mod(cb+j+n-1,mn)+1,...    %  _|
                mod(cb+mjn+n,mn)+1,...    %  ¯|
                cb+mjn+1];                % |¯
        t{3}{cv}=[...
                mod(cb+j+n-1,mn)+1,...    % >
                cb+mjn+1,...              % ^
                mod(cb+j+mn-n-1,mn)+1,... % <
                cb+mod(j+n-2,n)+1];       % v
        
        % vertices/derivatives (geometry)
        % r=1 jets are of the form:
        %      f f'u f'v
        % x: [ x x'u x'v]
        % y: [ y y'u y'v]
        % z: [ z z'u z'v]
        u=(i-1)*du; v=(j-1)*dv;
        f=  [  (R+r*cos(u))*cos(v);  (R+r*cos(u))*sin(v);   r*sin(u)];
        fp= [[    -r*sin(u)*cos(v);     -r*sin(u)*sin(v);   r*cos(u)]*du , ...
             [ -(R+r*cos(u))*sin(v);  (R+r*cos(u))*cos(v);         0]*dv ];
        fpp=[[    -r*cos(u)*cos(v);     -r*cos(u)*sin(v);  -r*sin(u)]*du^2 , ...
             [      r*sin(u)*sin(v);     -r*sin(u)*cos(v);         0]*du*dv , ...
             [ -(R+r*cos(u))*cos(v); -(R+r*cos(u))*sin(v);         0]*dv^2];
    
        if jetorder==0
            vi = [f];
        elseif jetorder==1,
            vi= [f fp];
        elseif jetorder==2,
            vi= [f fp fpp];
        end
        
        t{1}(cv,:,:)=vi;
    end
end

% 
% Copyright (c) 2005. Kyle McDonald and Thomas Yu
% 