function sdata = SubdivideEdge_Butterfly(e)
% SubdivideEdge_Butterfly --Implements the Loop scheme for edges in triangular meshes.
%  Usage
%    EdgeVertex=SubdivideEdge_Butterfly(edge)
%  Inputs
%    edge        The edge to be subdivided
%  Outputs
%    sdata       Edge vertex
%
%                   Mask (interior edge):
%                          1/8  
%               -1/16 o-----o-----o -1/16
%                      \   / \   /
%                       \ /   \ / 
%                    1/2 o--v--o 1/2  
%                       / \   / \
%                      /   \ /   \
%               -1/16 o-----o-----o -1/16     
%                         1/8                        
%
%                   Mask (boundary edge):
%                          9/16        9/16 
%               -1/16 o-----o-----v-----o-----o -1/16
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.4 (p. 68-70)
%  
global VL FL NL EL EFL

vw=EL(e,1); ve=EL(e,2);
pw = VL(vw,:); pe = VL(ve,:);
[vn,vs] = Corner(vw,ve); pn = VL(vn,:);
e=sort([vn,vw]); [goo,nw]=Corner(e(1),e(2));
e=sort([vn,ve]); [goo,ne]=Corner(e(1),e(2));

if vs~=0, %Interior edge (we have the inner diamond with possible wings missing).
    ps = VL(vs,:); 
    e=sort([vs,vw]); [goo,sw]=Corner(e(1),e(2));
    e=sort([vs,ve]); [goo,se]=Corner(e(1),e(2));
    if(ne~=0) e=sort([vn,ve]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],vw); pne = VL(c,:);
    else pne = pe+pn-pw; end
    if (nw~=0)e=sort([vn,vw]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],ve); pnw = VL(c,:);
    else pnw = pw+pn-pe; end
    if (se~=0)  e=sort([vs,ve]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],vw); pse = VL(c,:);
    else pse = ps+pe-pw; end
    if (sw~=0) e=sort([vs,vw]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],ve); psw = VL(c,:);
    else psw = pw+ps-pe; end
    sdata = (pw+pe)/2 + (pn+ps)*1/8 + (pnw+pne+psw+pse)*(-1/16);
    
else %the edge is on the boundary
    NL1 = NL{vw}; NL2 = NL{ve};
    if ve==NL1(1), vww = NL1(length(NL1)); else vww = NL1(1); end
    if vw==NL2(1), vee = NL2(length(NL2)); else vee = NL2(1); end
    pww = VL(vww,:);
    pee = VL(vee,:);
    sdata = (pw+pe)*9/16 + (pww+pee)*(-1/16);
end