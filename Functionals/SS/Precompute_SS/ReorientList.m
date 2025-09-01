function list = ReorientList(list, v1,v2)
% Given two adjacent entries v1,v2 in list, this routine
% reorders the list so that v1 and v2 are the first two entries 
% but leaving the cyclic ordering of the list unchanged.
% 

ii = find(~(list - v1)); % index of v1 in list
ii_next = ii + 1;
if ii_next>length(list), ii_next=1; end
if list(ii_next) ~= v2, % reverse the direction of list 
    list = fliplr(list); 
end
ii = find(~(list - v1));
list=circshift(list',-(ii-1))'; % shift v1 to the first position
list = full(list);