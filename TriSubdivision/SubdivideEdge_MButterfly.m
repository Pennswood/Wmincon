function sdata = SubdivideEdge_MButterfly(e)
% SubdivideEdge_MButterfly --Implements the Loop scheme for edges in triangular meshes.
%  Usage
%    EdgeVertex=SubdivideEdge_MButterfly(edge)
%  Inputs
%    edge        The edge to be subdivided
%  Outputs
%    sdata       Edge vertex
%
%                   Mask (ordinary interior edge):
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
%                  Mask (ordinary boundary edge):
%                          9/16        9/16 
%               -1/16 o-----o-----v-----o-----o -1/16
%
%                   Mask (extraordinary edge): 
%                   See Figure 3.16 (p. 69) of the reference.
%
%    Reference:  SIGGRAPH 1998 Course Notes, "Subdivision for Modeling and Animation." Chapter 3.4.4 (p. 68-70)
%                See also:
%                Interpolating Subdivision for Meshes With Arbitrary Topology, 
%                by Denis Zorin, Peter Schröder, and Wim Sweldens. Tech. Rep. CS-TR-96-06.
% 
global VL FL NL EL EFL

vw=EL(e,1); ve=EL(e,2);
valence1 = length(NL{vw}); valence2 = length(NL{ve});
pw = VL(vw,:); pe = VL(ve,:);
[vn,vs] = Corner(vw,ve); pn = VL(vn,:);
e=sort([vn,vw]); [goo,nw]=Corner(e(1),e(2));
e=sort([vn,ve]); [goo,ne]=Corner(e(1),e(2));

if valence1==6 & valence2==6, % ordinary edge: both adjacent vertices are ordinary.
    %Do Regular Butterfly Scheme   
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
    else %Boundary edge
        NL1 = NL{vw}; NL2 = NL{ve};
        if ve==NL1(1), vww = NL1(length(NL1)); else vww = NL1(1); end
        if vw==NL2(1), vee = NL2(length(NL2)); else vee = NL2(1); end
        pww = VL(vww,:); pee = VL(vee,:);
        sdata = (pw+pe)*9/16 + (pww+pee)*(-1/16);
    end 
else % extraordinary edge: one or both of the adjacent vertices is exraordinary.
    
    if vs~=0, %Interior edge (we have the inner diamond with possible wings missing).
        %Use Modified Butterfly Scheme.
        nlist1 = NL{vw}; nlist2 = NL{ve};
        % 1. modify nlist1 so that nlist1(1)=v2
        ind=find(nlist1==ve);
        nlist1 = [nlist1(ind:valence1), nlist1(1:(ind-1))];
        % 2. modify nlist2 so that nlist2(1)=v1
        ind=find(nlist2==vw);
        nlist2 = [nlist2(ind:valence2), nlist2(1:(ind-1))];
        %% weights for e.v. rule
        si1 = weights(valence1); si2 = weights(valence2);
        %%
        
        ps = VL(vs,:); 
        e=sort([vs,vw]); [goo,sw]=Corner(e(1),e(2));
        e=sort([vs,ve]); [goo,se]=Corner(e(1),e(2));
        
        if valence1~=6, %vw is extraordinary
            neighbors=NL{vw};
            Interior = (length(find([EFL(vw,neighbors(1)), EFL(neighbors(1),vw)]))>1)&...
                (length(find([EFL(vw,neighbors(valence1)), EFL(neighbors(valence1),vw)]))>1);
            if Interior | valence1 > 6%Not a half-boundary edge.
                sdata1 = (1-sum(si1))*VL(vw,:);
                for nhb=1:valence1, sdata1 = sdata1+si1(nhb)*VL(nlist1(nhb),:); end
                sdata = sdata1;
            else
                if(ne~=0) e=sort([vn,ve]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],vw); pne = VL(c,:);
                else pne = pe+pn-pw; end
                if (nw~=0)e=sort([vn,vw]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],ve); pnw = VL(c,:);
                else pnw = pw+pn-pe; end
                if (se~=0)  e=sort([vs,ve]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],vw); pse = VL(c,:);
                else pse = ps+pe-pw; end
                if (sw~=0) e=sort([vs,vw]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],ve); psw = VL(c,:);
                else psw = pw+ps-pe; end
                sdata1 = (pw+pe)/2 + (pn+ps)*1/8 + (pnw+pne+psw+pse)*(-1/16);
                sdata = sdata1;
            end
        end
        if valence2~=6, %ve is extraordinary
            neighbors=NL{ve};
            Interior = (length(find([EFL(ve,neighbors(1)), EFL(neighbors(1),ve)]))>1)&...
                (length(find([EFL(ve,neighbors(valence2)), EFL(neighbors(valence2),ve)]))>1);
            if Interior | valence2>6 %Not a half-boundary edge.
                
                sdata2 = (1-sum(si2))*VL(ve,:);
                for nhb=1:valence2, sdata2 = sdata2+si2(nhb)*VL(nlist2(nhb),:); end
                sdata = sdata2;
            else 
                if(ne~=0) e=sort([vn,ve]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],vw); pne = VL(c,:);
                else pne = pe+pn-pw; end
                if (nw~=0)e=sort([vn,vw]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],ve); pnw = VL(c,:);
                else pnw = pw+pn-pe; end
                if (se~=0)  e=sort([vs,ve]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],vw); pse = VL(c,:);
                else pse = ps+pe-pw; end
                if (sw~=0) e=sort([vs,vw]); [c1,c2]=Corner(e(1),e(2)); c=setdiff([c1,c2],ve); psw = VL(c,:);
                else psw = pw+ps-pe; end
                sdata2 = (pw+pe)/2 + (pn+ps)*1/8 + (pnw+pne+psw+pse)*(-1/16);
                sdata = sdata2;
            end
        end
        if (valence1~=6 & valence2~=6), 
        if length(sdata1)~=length(sdata2)
            sdata1
            sdata2
        end
        sdata=(sdata1+sdata2)/2; end
    else %Boundary edge
        NL1 = NL{vw}; NL2 = NL{ve};
        if ve==NL1(1), vww = NL1(length(NL1)); else vww = NL1(1); end
        if vw==NL2(1), vee = NL2(length(NL2)); else vee = NL2(1); end
        pww = VL(vww,:); pee = VL(vee,:);
        sdata = (pw+pe)*9/16 + (pww+pee)*(-1/16);
    end    
end

function si = weights(valence)
global VL FL NL EL EFL
if valence==3,
    si = [5/12, -1/12, -1/12];
elseif valence==4,
    si =  [3/8, 0, -1/8, 0];
else
    ii = 0:(valence-1); an = 2*pi/valence;
    si = (1/valence) * (1/4 + cos(ii*an)  + 1/2*cos(ii*2*an));
end