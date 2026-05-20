function dx = calcconc(t,x,m0,taum,xPI,taux)

global gr tg 

%% calculate emissions
gdp = (1 + gr)^min(t,tg);
m = m0*gdp*exp(-t/taum);

dx = m - (x-xPI)/taux;

