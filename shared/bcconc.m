function dx = bcconc(t,x)

global taux1 m01 gr taum1 x1_PI

%% calculate emissions
gdp = (1 + gr)^min(t,50);
m1 = m01*gdp*exp(-t/taum1);

dx = m1 - (x-x1_PI)/taux1;

