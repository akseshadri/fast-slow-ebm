function [timp,xco2] = co2concpulse(m0)

tpast = 0:10; 
tfuture = 11:100;

t = [tpast'; tfuture'];
m = zeros(size(t));

m0 = m0*120/9.5e14; % ppmv CO2
m(10) = m0;

%% concentration

timp = linspace(0,100,101);
imp = 0.276*exp(-timp/4.30)+0.282*exp(-timp/36.5)+0.224*exp(-timp/394)+0.217;

xco2 = conv(m,imp) + 285; % ppm

%% output
timp = timp(1:101);
xco2 = xco2(1:101);

