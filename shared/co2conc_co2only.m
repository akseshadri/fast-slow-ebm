function [timp,xco2,m1] = co2conc_co2only(gr,tstab,taum2)

[tpast,mpast] = textread('co2.txt');

mpast = mpast*3.67*1e9; % kg CO2
mpast = mpast*120/9.5e14; % ppmv CO2

tpast = tpast - max(tpast);

tfuture = linspace(1,1000,1000)';
m0 = mpast(numel(mpast));

gdp = (1 + gr).^min(tfuture,tstab);
mfuture = m0*gdp.*exp(-tfuture/taum2);

t = [tpast; tfuture];

m = [mpast; mfuture];
m1 = cumsum(m);

timp = linspace(0,1500,1501);

imp = 0.276*exp(-timp/4.30)+0.282*exp(-timp/36.5)+0.224*exp(-timp/394)+0.217;

timp = timp + 1751; 

%% concentration
xco2 = conv(m,imp) + 285; % ppm

%% plot
%subplot(2,1,1),plot(timp(1:750),m(1:750),'r'), hold on, 
%subplot(2,1,2),plot(timp(1:750),xco2(1:750), 'b'),  

%% output
timp = timp(1:1250);
xco2 = xco2(1:1250);
m1 = m1(1:1250)';
