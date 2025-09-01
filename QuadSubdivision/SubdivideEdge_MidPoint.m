function sdata = SubdivideEdge_MidPoint(e)

global VL FL NL EL EFL

vw=EL(e,1); ve=EL(e,2);
pw = VL(vw,:); pe = VL(ve,:);
sdata = (pw+pe)/2;
