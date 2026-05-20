%% PaperFig3.m - Figure 3 + SI Figures 1-8: Approximation error across GCMs
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Evaluates the accuracy of the approximate global warming expression
%% (Eq. 26) against numerical integration for the 16 sets of EBM
%% parameters estimated by Geoffroy et al. (2013b) for CMIP5 GCMs.
%%
%% Figure 3 shows:
%%   (a) histogram of maximum approximation error during 2100-2200,
%%   (b) maximum error vs. maximum global warming in that period.
%% The error is smaller than 0.1 K in all cases.
%%
%% SI Figures 1-8 (generated as MATLAB figures 1-8) show time-series
%% comparisons of T_s and T_d (numerical vs. approximation) for each
%% of the 16 GCMs, plotted in pairs.
%%
%% Dependencies: co2conc, bcconc, twoboxmodel, forcing
%% Data files:   heatcapacity.txt, betaandnu.txt, histF.txt, RFother.txt,
%%               co2.txt
%% -----------------------------------------------------------------------

clear, close all

global RFflag F01 x01 taux1 m01 gr taum1 x1_PI x2_PI cs cd beta nu gamma tbc x1 tco2 x2 thist Fhist tpd Fpd t45 F45 t85 F85

RFflag = 2;

palexact = {'k','b','r'};
palapprox = {'k--','b--','r--'};

modellist= {'BCC-CSM1–1','BNU-ESM','CanESM2','CCSM4','CNRM-CM5.1','CSIRO-Mk3.6.0','FGOALS-s2','GFDL-ESM2M','GISS-E2-R','HadGEM2-ES','INM-CM4','IPSL-CM5A-LR'...
    ,'MIROC5','MPI-ESM-LR','MRI-CGCM3','NorESM1-M'}; 

%% read heat capacities and gamma
dat1 = textread('heatcapacity.txt');
cslist = dat1(:,1); cdlist = dat1(:,2); gammalist = dat1(:,3);

%% read other parameters
dat2 = textread('betaandnu.txt');
betalist = dat2(:,2); nulist = dat2(:,3);

%% emission parameters (CO2)
taux2 = 150; % years
x02 = 400; % ppm
m0 = 4.7; % ppm
x2_PI = 285; % ppm

gr = 0.03;
taum2 = 30;

%% emissions parameters (BC)
taux1 = 10/365; % 10 days, in years
x01 = 200e6; % kg
m01 = 8.6e9; % kg/year
x1_PI = 32e6;
F01 = 0.2; % W/m^2

taum1 = 30;

%% tlist and initialize
tlist = linspace(0,250,1000);

Ts0 = 0.0; Td0 = 0.0;

%% ODE options
optionsc = odeset('RelTol',1e-2,'AbsTol',1e5,'MaxStep',1.0);
optionst = odeset('RelTol',1e-4,'AbsTol',[1e-2 1e-2],'MaxStep',1.0);

%% Load historical RF
[thist,Fhist] = textread('histF.txt');
mintime = min(thist); maxtime = max(thist);

%% Load RF scenarios
[tpd,Fpd,t45,F45,t85,F85] = textread('RFother.txt');

%% Simulation loop
memat = NaN(16,1);
mtmat = NaN(16,1);

for n = 1:16
    
    
    %% Assign parameters
    cs = cslist(n);
    cd = cdlist(n);
    epsilon = cs/cd;
    r = 1/epsilon;
    beta = betalist(n);
    gamma = gammalist(n);
    nu = nulist(n);
        
    %% BC concentrations
    [tbcfine,x1fine] = ode45(@bcconc,[0 2500-2014], x01, optionsc);
    tbcfine = tbcfine + 2014;
    
    tbc = min(tbcfine):max(tbcfine);
    x1 = interp1(tbcfine,x1fine,tbc);
    
    %% CO2 concentrations
    [tco2,x2] = co2conc(gr,taum2);
    
    %% solve 2-box model
    [s,Y] = ode45(@twoboxmodel,[mintime 2500],[Ts0 Td0],optionst);
    
    Ts = Y(:,1); [Tsmax,indexmax] = max(Ts);
    
    Td = Y(:,2);
    
    %% compute forcing
    slist = mintime:2500;
    F = forcing(slist);
    
    %% Calculate parameters for slow coordinates
    b1 = (beta + nu*gamma) / cs;
    b2 = nu*gamma / cs;
    b3 = gamma / cs;
    b4 = gamma / cs;
    
    %% taud and tau1, tau2
    tauD = cd*(beta+nu*gamma)/nu/gamma^2;
    tau1 = cd*(beta+nu*gamma)/beta/gamma;
    tau2 = cs/(beta+nu*gamma);
    
    %% Simulate approx
     
    slist_zeroed = slist - min(slist);
    
    sl = linspace(min(slist_zeroed),max(slist_zeroed),5000);
    Fl = interp1(slist_zeroed,F,sl);
    F1l = cumsum(Fl);
    F2l = cumsum(F1l);
    F3l = cumsum(F2l);
    
    Tsest = NaN(numel(sl)-2,1);
    Tdest = NaN(numel(sl)-2,1);
    
    Tsest2 = NaN(numel(sl)-2,1);
    Tdest2 = NaN(numel(sl)-2,1);
    
    for i  = 1:numel(sl)-2
        si = sl(i);
        zi = sl(1:i); dzi = diff(sl(1:i+1));
        Fllisti = Fl(1:i);
        Fli = Fl(i);
        
        dz = dzi(1); 
        F1i = F1l(i)*dz; F2i = F2l(i)*dz^2; F3i = F3l(i)*dz^3;
        
        Tsesti = tau2/cs*(Fli + 1/tauD*exp(-si/tau1)*sum(exp(zi/tau1).*Fllisti.*dzi));
        Tdesti = epsilon*b3/cs/b1*(exp(-si/tau1)*sum(exp(zi/tau1).*Fllisti.*dzi));
        
        Tsest2i = tau2/cs*(Fli + 1/tauD*(F1i-F2i/tau1+F3i/tau1^2));
        Tdest2i = epsilon*b3/cs/b1*((F1i-F2i/tau1+F3i/tau1^2));
        Tsest(i) = Tsesti;
        Tdest(i) = Tdesti;
        Tsest2(i) = Tsest2i;
        Tdest2(i) = Tdest2i;
    end
    
    xest = Tsest;
    yest = Tdest;
    
    %% Calculate error
    sl_abs = sl + min(slist);
    
    iuse1error = sl_abs >= 2100 & sl_abs <= 2200;
    xestuse = xest(iuse1error);
    s1use = sl_abs(iuse1error);
    
    iuse2error = s >= 2100 & s <= 2200;
    s2use = s(iuse2error);
    xuse = Ts(iuse2error);
    
    xusecompare = interp1(s2use,xuse,s1use);
    
    error = (xestuse - xusecompare');
    maxerror = max(error);
    maxtemp = max(xusecompare);
    
    memat(n) = maxerror;
    mtmat(n) = maxtemp;
    
    %% Plot SI figs
    nfig = floor((n+1)/2);
    nsub = mod(n,2);
    
    sp1 = 1+2*abs(nsub-1); sp2 = 2+2*abs(nsub-1);
    
    modeln = char(modellist(n));
    figure(nfig), subplot(2,2,sp1), plot(s,Ts, char(palexact(1)), 'LineWidth', 1.0), hold on, ...
        plot(sl_abs(1:numel(sl)-2),Tsest, char(palapprox(1)), 'LineWidth', 1.0), xlabel('year'), ylabel('global warming, T_s  (K)'),...
        xlim([1750 2200]), title(modeln)
    
    figure(nfig), subplot(2,2,sp2), plot(s,Td, char(palexact(1)), 'LineWidth', 1.0), hold on, ...
        plot(sl_abs(1:numel(sl)-2),Tdest, char(palapprox(1)), 'LineWidth', 1.0), xlabel('year'), ylabel('deep-ocean temperature anomaly, T_d  (K)'),...
        xlim([1750 2200]), title(modeln) 
    
   
end

%% plot fig 3
[n,errh] = hist(memat,4);

figure, subplot(1,2,1), plot(errh,n, 'k+-'), xlabel('maximum error in temperature (K)'), ylabel('histogram counts'),...
    subplot(1,2,2), plot(mtmat,memat,'kx'), xlabel('maximum global warming (K)'), ylabel('maximum error (K)')
