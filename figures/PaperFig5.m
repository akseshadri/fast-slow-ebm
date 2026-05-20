%% PaperFig5.m - Figure 5: Condition for a global warming peak
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Illustrates the necessary condition for global warming to peak and
%% then decline (Eq. 34), for three emissions scenarios with different
%% CO2 mitigation timescales (tau_m = 20, 50, 100 years).  Two panels:
%%   (a) factors in Eq. (34): solid lines show 1/tau_F(t) and dashed
%%       lines show 1/tau_D - r_d(t)/tau_1; where the solid line
%%       exceeds the dashed line, temperature is decreasing,
%%   (b) rate of global warming dT_s/dt; critical points (where the
%%       rate equals zero) correspond to intersections in panel (a).
%% For tau_m = 20 years two critical points exist (peak then decline);
%% for the other scenarios, global warming never reaches a true peak.
%%
%% Dependencies: co2conc, bcconc, twoboxmodel, forcing, getnpointavg
%% Data files:   heatcapacity.txt, betaandnu.txt, histF.txt, RFother.txt,
%%               co2.txt
%% -----------------------------------------------------------------------

clear, close all

global RFflag F01 x01 taux1 m01 gr taum1 x1_PI x2_PI cs cd beta nu gamma tbc x1 tco2 x2 thist Fhist tpd Fpd t45 F45 t85 F85

RFflag = 2;

palline = {'k','b','r'};
paldash = {'k--','b--','r--'};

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
taum2list = [20 50 100];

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

%% Assign parameters
cs0 = 8.2; % W*yr / m^2.K
cd0 = 109;
ctot0 = cs0 + cd0;
cs = cs0; cd = cd0;
epsilon = 0.075; r = 1/epsilon;

gamma = 0.67; % W/m^2.K
nu = 1.28; % efficacy of ocean heat uptake
DeltaTECS = 3.1; % K

beta = 5.35*log(2)/DeltaTECS; % W/m^2.K


%% BC concentrations
[tbcfine,x1fine] = ode45(@bcconc,[0 2500-2014], x01, optionsc);
tbcfine = tbcfine + 2014;

tbc = min(tbcfine):max(tbcfine);
x1 = interp1(tbcfine,x1fine,tbc);

for count = 1:numel(taum2list)
    taum2 = taum2list(count);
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
    
    %% Calculate rhs
    rd = Tsests./Tsestf;
    rhs = 1/tauD - rd/tau1;
    
    %% Calculate lhs
    dFl = diff(Fl)./diff(sl);
    sl2 = getnpointavg(sl,2);
    Flsl2 = interp1(sl,Fl,sl2);
    lhs = -dFl./Flsl2;
    
    %% Calculate dT/dt
    Tssl = interp1(s,Ts,sl_abs);
    dTs = diff(Tssl)./diff(sl_abs);
    s2 = getnpointavg(sl_abs,2);
    
    %% Plot fig 5
    figure(5), subplot(2,1,1), plot(sl_abs(1:numel(sl)-2),rhs, char(paldash(count)),'LineWidth',1), hold on, ...
        xlabel('year'), ylabel('factors in eqn. (34) (years^{-1})'),...
        plot(sl_abs(1:numel(sl)-1),lhs, char(palline(count)),'LineWidth',1),
    xlim([2020 2200]), ylim([-0.005 0.005])
    
    subplot(2,1,2), plot(s2,dTs,char(palline(count)),'LineWidth',1), xlabel('year'), ylabel('rate of global warming (K a^{-1})'), hold on, xlim([2020 2200]), ylim([-0.002 0.035]), grid on, 
    
end
