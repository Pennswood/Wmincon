% We changed the name of this discrete Willmore energy from 'HKS' to 
% 'Centroid'. This function is for compatibility with our ENUMATH paper.

function [W,dW] = W_PL_HKS(cmesh)

[W,dW] = W_PL_Centroid(cmesh);

end
