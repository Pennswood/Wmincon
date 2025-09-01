function sdata = SubdivideEdge_Zero(e)
% SubdivideEdge_Zero --Implements the edges rule for triangular meshes wih only valence 3 and 6 vertices and no boundary.
%  Usage
%    EdgeVertex=SubdivideEdge_Zero(edge)
%  Inputs
%    edge        The edge to be subdivided
%  Outputs
%    sdata       Edge vertex
%
%                   Mask (interior edge connecting a valence 6 and 6 vertex):
%                          
%                      o----o----o
%                     /\   / \  / \
%                    /  \ /   \/   \
%                   o----o--v--o----o
%                    \   /\   /\   /
%                     \ /  \ /  \ /
%                      o----o----o
%                         
%
%                   Mask (interior edge connecting a valence 3 and 6 vertex):
%
%                      c        d
%                      o--------o
%                      |\       | \
%                      | \      |  \
%                      |  o--v--o---o e
%                      | /      |  /
%                      |/       | /
%                      o--------o
%                      c        d
%
%    Reference:  
% 

global VL FL NL EL EFL

vw=EL(e,1);
ve=EL(e,2);
valence1 = length(NL{vw}); valence2 = length(NL{ve});

if valence2==3
    if valence1==6
        vw=EL(e,2);
        ve=EL(e,1);
        valence1 = length(NL{vw}); valence2 = length(NL{ve});
    end
end
if valence1==3
    ee=15/7/128;
    d=1/64+ee;
    b=11/32-4*ee;
    c=9/64+3*ee;
    c=[c,c];
end
   
pw = VL(vw,:);
pe = VL(ve,:);
[vn,vs] = Corner(vw,ve);
pn = VL(vn,:);
if valence1==6 && valence2==6,
    if vs~=0, % Interior Edge
    [vnw1,vnw2] = Corner(vn,vw);
    [vsw1,vsw2] = Corner(vs,vw);
    [vne1,vne2] = Corner(vn,ve);
    [vse1,vse2] = Corner(vs,ve);
    vwneigbor=NL{vw};
    veneigbor=NL{ve};
    pw1=VL(vwneigbor(1),:);
    pw2=VL(vwneigbor(2),:);
    pw3=VL(vwneigbor(3),:);
    pw4=VL(vwneigbor(4),:);
    pw5=VL(vwneigbor(5),:);
    pw6=VL(vwneigbor(6),:);
    pe1=VL(veneigbor(1),:);
    pe2=VL(veneigbor(2),:);
    pe3=VL(veneigbor(3),:);
    pe4=VL(veneigbor(4),:);
    pe5=VL(veneigbor(5),:);
    pe6=VL(veneigbor(6),:);
    ps = VL(vs,:); 
    sdata = pw1+pw2+pw3+pw4+pw5+pw6+pe1+pe2+pe3+pe4+pe5+pe6+ ...
        2*(VL(vse1,:)+VL(vse2,:)+VL(vne1,:)+VL(vne2,:)+VL(vsw1,:)+VL(vsw2,:)+VL(vnw1,:)+VL(vnw2,:));
    sdata=sdata+16*(ps+pn)+34*(pw+pe);
    sdata=1/128*sdata;
    
    else    %Boundary Edge
        sdata=1/2*(pw+pe);
    end
elseif valence2==6 && valence1==3
    if vs~=0
        ps=VL(vs,:);
        [vne1,vne2]=Corner(vn,ve);
        if vne1==vw
            vne=vne2;
        else
            vne=vne1;
        end
        [vse1,vse2]=Corner(vs,ve);
          if vse1==vw
            vse=vse2;
        else
            vse=vse1;
        end
        [vee1,vee2]=Corner(ve,vne);
        if vee1==vn
            vee=vee2;
        else
            vee=vee1;
        end
        NLw=NL{vw};
        for j=1:length(NLw)
            if NLw(j)==vn
                break
            end
        end
        NLw=[NLw(j:length(NLw)),NLw(1:j-1)];
        if NLw(2)==ve
            NLw=[NLw(3:length(NLw)),NLw(1)];
        else
            NLw=[NLw(1:length(NLw)-1)];
        end
        sdata=(b*pe+d*(VL(vne,:)+VL(vse,:))+ee*VL(vee,:)+c*(VL(NLw,:))+(1-sum(c)-2*d-b-ee)*pw);    
    else
        sdata=1/2*(pw+pe);
    end
else 
    sdata=1/2*(pw+pe);
end

% 
% Copyright (c) 2010. Sara Grundel and Thomas Yu
% 