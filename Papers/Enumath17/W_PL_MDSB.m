% We changed the name of this discrete Willmore energy from 'MDSB' to
% 'Voronoi'. This function is for compatibility with our ENUMATH paper.

function [W,dW] = W_PL_MDSB(cmesh)

[W,dW] = W_PL_Voronoi(cmesh);

end
