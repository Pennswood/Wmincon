function [v0,m0]=ReducedVM(A,Vol,M)

v0 = Vol/(4*pi/3)/(A/4/pi)^1.5;
m0 = M/(4*pi*(A/4/pi)^.5);