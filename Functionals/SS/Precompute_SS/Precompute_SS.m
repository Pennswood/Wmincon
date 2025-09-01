function mesh = Precompute_SS(cmesh, scheme, errReg, errIrreg)
% precompute data for WAVM computation

if isequal(scheme, 'Loop')
    mesh = Precompute_Loop(cmesh, errReg, errIrreg);
elseif isequal(scheme, 'C2g0')
    mesh = Precompute_C2g0(cmesh, errReg, errIrreg);
else
    disp('This code only handles two schemes: Loop and C2G0');
end
