%% PaperFig4.m -- Figure 4: Damping-timescale, slow time-constant, and r_d
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Plots variables appearing in the condition for a global warming peak
%% (Section 4.1), using EBM parameters from 16 CMIP5 GCMs.  Three panels:
%%   (a) damping-timescale tau_D vs. slow time-constant tau_1,
%%   (b) histogram of the ratio tau_D / tau_1,
%%   (c) ratio r_d(t) of slow-to-fast warming contributions over time,
%%       for a typical emissions scenario.
%% The damping-timescale is generally a few hundred years; ratio tau_D/tau_1
%% is typically around 1-3; r_d is small in the first half of this century
%% but grows as integrals of forcing accumulate.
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

tauDlist = NaN(16,1);
tau1list = NaN(16,1);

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
    
    tauDlist(n) = tauD;
    tau1list(n) = tau1; 
    
    %% Simulate approx
    slist_zeroed = slist - min(slist);
    
    sl = linspace(min(slist_zeroed),max(slist_zeroed),5000);
    sl_abs = sl + min(slist); 
    
    Fl = interp1(slist_zeroed,F,sl);
    F1l = cumsum(Fl);
    F2l = cumsum(F1l);
    F3l = cumsum(F2l);
    
    Tsest = NaN(numel(sl)-2,1);
    Tdest = NaN(numel(sl)-2,1);
    
    Tsestf = NaN(numel(sl)-2,1);
    Tsests = NaN(numel(sl)-2,1);
    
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
        Tsestfi = tau2/cs*(Fli);
        Tsestsi = Tsesti - Tsestfi;
        
        Tdesti = epsilon*b3/cs/b1*(tau2*Fli + exp(-si/tau1)*sum(exp(zi/tau1).*Fllisti.*dzi));
        
        Tsest2i = tau2/cs*(Fli + 1/tauD*(F1i-F2i/tau1+F3i/tau1^2));
        Tdest2i = epsilon*b3/cs/b1*(tau2*Fli + (F1i-F2i/tau1+F3i/tau1^2));
        Tsest(i) = Tsesti;
        Tsestf(i) = Tsestfi;
        Tsests(i) = Tsestsi;
        
        Tdest(i) = Tdesti;
        Tsest2(i) = Tsest2i;
        Tdest2(i) = Tdest2i;
    end
    
    %% Calculate r_d
    rd = Tsests./Tsestf;
    
       
    %% Plot fig 4
      
    figure(4), subplot(1,3,3), plot(sl_abs(1:numel(sl)-2),rd, 'LineWidth',1), hold on, ...
        xlabel('year'), ylabel('slow response / fast response, r_d'),...
        xlim([2000 2200]), 
    
   
end

%% plot fig 4
figure(4), 
subplot(1,3,1), plot(tau1list,tauDlist,'kx'), xlabel('slow time-constant \tau_1 (years)'), ylabel('damping-timescale \tau_D (years)') , ...
    grid on

rtau = tauDlist./tau1list; 
[n,hr] = hist(rtau,4);
subplot(1,3,2), plot(hr,n, 'k+-'), xlabel('ratio \tau_D / \tau_1'), ylabel('histogram counts'),...
  
