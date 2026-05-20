%% PaperFig8_9.m — Figures 8 and 9: Peak warming metric and errors
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Computes the peak warming metric f(F_i, t_wp) from Eq. (42) and its
%% simplified approximation f-hat from Eq. (44) for four climate forcers:
%% CO2, N2O, CH4, and black carbon (BC).
%%
%% Figure 8: isopleths of the metric (W m^-2) as a function of the year
%% at which peak warming is assumed to occur (x-axis) and the e-folding
%% mitigation timescale tau_m (y-axis).  Multiplying by tau_2/c_s =
%% 0.49 K W^-1 m^2 gives the contribution to peak warming (K).  CO2
%% dominates, but other forcers are non-negligible.
%%
%% Figure 9: percentage error from using the simplified approximation
%% (Eq. 44) instead of Eq. (42).  Errors are small for short time-
%% horizons (a few percent), confirming that the slow contribution can
%% be estimated from the integral of forcing alone.
%%
%% Emissions scenarios assume 4% economic growth for 60 years.  N2O and
%% CH4 radiative forcing uses formulas from Byrne and Goldblatt (2014).
%%
%% Dependencies: co2conc_co2only, calcconc
%% Data files:   co2.txt
%% -----------------------------------------------------------------------

clear, close all

global gr tg 
RFflag = 2;


%% Conversion factors
cn2o = 5.148e12*44/28.96;
cch4 = 5.148e12*16/28.96;

%% Inputs for emissions
taux2 = 114; % N2O
taux3 = 12;  % CH4
taux4 = 10/365; % BC

F02 = 0.17; % W/m^2
F03 = 0.49;
F04 = 0.21;

gr = 0.04; 
tg = 60; % years

xpi2 = 0.27*cn2o; % kg
x02 = 0.32*cn2o; % kg
 
xpi3 = 0.8*cch4; % kg
x03 = 1.8*cch4; % kg

xpi4 = 32e6; % kg
x04 = 200e6; % kg 

m02 = 16.3*44/28*1e9; % kg/year
m03 = 350e9; % kg/year
m04 = 8.6e9; % kg/year  

%% emission parameters (CO2)
x1_PI = 285; % ppm 

%% 2-box model parameters

cs0 = 8.2; % W*yr / m^2.K
cd0 = 109;
ctot0 = cs0 + cd0;
cs = cs0; cd = cd0;
epsilon = 0.075; r = 1/epsilon;

gamma = 0.67; % W/m^2.K
nu = 1.28; % efficacy of ocean heat uptake
DeltaTECS = 3.1; % K

beta = 5.35*log(2)/DeltaTECS; % W/m^2.K

%% taud and tau1, tau2
tauD = cd*(beta+nu*gamma)/nu/gamma^2;
tau1 = cd*(beta+nu*gamma)/beta/gamma;

%% Input list of mitigation timescales
taumlist = linspace(5,100,96);

%% Input list of years
maxtime = 500;

%% ODE options
optionsc = odeset('RelTol',1e-2,'AbsTol',1e6,'MaxStep',1.0);

%% Loop, for each value of mitigation timescale
tlist = 2015:2200;
f1mat = NaN([numel(tlist) numel(taumlist)]);
f2mat = NaN([numel(tlist) numel(taumlist)]);
f3mat = NaN([numel(tlist) numel(taumlist)]);
f4mat = NaN([numel(tlist) numel(taumlist)]);

fa1mat = NaN([numel(tlist) numel(taumlist)]);
fa2mat = NaN([numel(tlist) numel(taumlist)]);
fa3mat = NaN([numel(tlist) numel(taumlist)]);
fa4mat = NaN([numel(tlist) numel(taumlist)]);

for count = 1:numel(taumlist)
    taum = taumlist(count)
    
    % CO2 concentration and forcing
    [t1,x1,m11] = co2conc_co2only(gr,tg,taum);
    it1start = find(t1==2015);
    it1end = find(t1==2200);
    
    t1 = t1(it1start:it1end);
    x1 = x1(it1start:it1end);
    
    F1 = 5.35*log(x1/x1_PI);
    
  
    % N2O concentration and forcing
    [t2r,x2r] = ode45(@(t,x) calcconc(t,x,m02,taum,xpi2,taux2),[0 maxtime], x02,optionsc);
    t2r = t2r + 2014;
    
    t2 = 2015:2200;
    x2 = interp1(t2r,x2r,t2);
    
    n = (x2/cn2o)*1e-6;
    n0 = (xpi2/cn2o)*1e-6;
    n1 = 2.5e-6;
    
    F2 = (3899*(sqrt(n)-sqrt(n0)) + 38256*(sqrt(n)-sqrt(n0)).^2).*(n<2.5) + (4.182 + 3*log(n/n1) + 0.5469*(log(n/n1)).^2).*(n>2.5);
    
    % CH4 concentration and forcing
    [t3r,x3r] = ode45(@(t,x) calcconc(t,x,m03,taum,xpi3,taux3),[0 maxtime], x03,optionsc);
    t3r = t3r + 2014;
    
    t3 = 2015:2200;
    x3 = interp1(t3r,x3r,t3);
    
    m = (x3/cch4)*1e-6;
    m0 = (xpi3/cch4)*1e-6;
    m1 = 2.5e-6;
    
    F3 = (1173*(sqrt(m)-sqrt(m0)) - 71636*(sqrt(m)-sqrt(m0)).^2).*(m<2.5) + (0.824 + 4/5*log(m/m1) + 1/5*(log(m/m1)).^2).*(m>2.5);
    
    % BC concentration and forcing
    [t4r,x4r] = ode45(@(t,x) calcconc(t,x,m04,taum,xpi4,taux4),[0 maxtime], x04,optionsc);
    t4r = t4r + 2014;
    
    t4 = 2015:2200;
    x4 = interp1(t4r,x4r,t4);
    
    F4 = x4*F04/x04;
        
    % Calculate f
    F1C = cumsum(F1); 
    F2C = cumsum(F2);
    F3C = cumsum(F3);
    F4C = cumsum(F4);
    
    f1 = F1 + 1/tauD*F1C;
    f2 = F2 + 1/tauD*F2C;
    f3 = F3 + 1/tauD*F3C;
    f4 = F4 + 1/tauD*F4C;
    
    f1mat(:,count) = f1; 
    f2mat(:,count) = f2; 
    f3mat(:,count) = f3;
    f4mat(:,count) = f4;
    
    %% more accurate approach
    t00 = 2015 - 1765; 
    
    for i = 1:numel(t1)
        t1i = t1(i);
        si = t1i - 1765; 
        zi = t1(1:i)-1765;
        
        F1listi = F1(1:i);
        F2listi = F2(1:i);
        F3listi = F3(1:i);
        F4listi = F4(1:i);
        
        F1i = F1(i);
        F2i = F2(i);
        F3i = F3(i);
        F4i = F4(i);
        
        fa1mat(i,count) = F1i + 1/tauD*exp(-si/tau1)*sum(exp(zi/tau1).*F1listi);
        fa2mat(i,count) = F2i + 1/tauD*exp(-si/tau1)*sum(exp(zi/tau1).*F2listi);
        fa3mat(i,count) = F3i + 1/tauD*exp(-si/tau1)*sum(exp(zi/tau1).*F3listi);
        fa4mat(i,count) = F4i + 1/tauD*exp(-si/tau1)*sum(exp(zi/tau1).*F4listi);
    end
    
end

%% Errors
er1 = 100*abs((fa1mat - f1mat)./fa1mat);
er2 = 100*abs((fa2mat - f2mat)./fa2mat);
er3 = 100*abs((fa3mat - f3mat)./fa3mat);
er4 = 100*abs((fa4mat - f4mat)./fa4mat);

%% Plot
figure(8),

lw = 1.5;
subplot(2,2,1), [c1,h1] = contour(tlist,taumlist,fa1mat', 'LineWidth',lw); caxis([0 max(max(fa1mat))]), clabel(c1), colorbar,...
    ylabel('mitigation timescale \tau_m (years)'), title('f(CO_2) (W m^{-2})'), %xlim([2040 2500])
subplot(2,2,2), [c2,h2] = contour(tlist,taumlist,fa2mat', 'LineWidth',lw); caxis([0 max(max(fa1mat))]), clabel(c2), colorbar, ...
    title('f(N_2O) (W m^{-2})'), %xlim([2040 2500])
subplot(2,2,3), [c3,h3] = contour(tlist,taumlist,fa3mat', 'LineWidth',lw); caxis([0 max(max(fa1mat))]), clabel(c3), colorbar, ...
    xlabel('year'), ylabel('mitigation timescale \tau_m (years)'), title('f(CH_4) (W m^{-2})'), %xlim([2040 2500])
subplot(2,2,4), [c4,h4] = contour(tlist,taumlist,fa4mat', 'LineWidth',lw); caxis([0 max(max(fa1mat))]), clabel(c4), colorbar, ...
    xlabel('year'), title('f(BC) (W m^{-2})'), %xlim([2040 2500])

figure(9),
subplot(2,2,1), [c1,h1] = contour(tlist,taumlist,er1', 'LineWidth',lw); caxis([0 max(max(er4))]), clabel(c1), colorbar, ...
    ylabel('mitigation timescale \tau_m (years)'), title('% error(CO_2)'), %xlim([2040 2500])
subplot(2,2,2), [c2,h2] = contour(tlist,taumlist,er2', 'LineWidth',lw); caxis([0 max(max(er4))]), clabel(c2), colorbar, ...
    title('% error(N_2O)'), %xlim([2040 2500])
subplot(2,2,3), [c3,h3] = contour(tlist,taumlist,er3', 'LineWidth',lw); caxis([0 max(max(er4))]), clabel(c3), colorbar, ...
    xlabel('year'), ylabel('mitigation timescale \tau_m (years)'), title('% error(CH_4)'), %xlim([2040 2500])
subplot(2,2,4), [c4,h4] = contour(tlist,taumlist,er4', 'LineWidth',lw); caxis([0 max(max(er4))]), clabel(c4), colorbar, ...
    xlabel('year'), title('% error(BC)'), %xlim([2040 2500])
