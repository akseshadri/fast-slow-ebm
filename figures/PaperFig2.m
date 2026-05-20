%% PaperFig2.m — Figure 2: Radiative forcing scenarios and EBM simulation
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Simulates the two-box energy balance model for three CO2 mitigation
%% timescales (tau_m = 20, 50, 100 years) with BC forcing.  Compares
%% numerical integration (solid) against the approximate solution of
%% Eq. (24) for T_s and Eq. (25) for T_d (dashed).  Four panels show:
%%   (a) radiative forcing F(t),
%%   (b) global warming T_s(t),
%%   (c) deep-ocean temperature anomaly T_d(t),
%%   (d) heat flux to deep ocean gamma*(T_s - T_d).
%% Default CMIP5 multi-model-mean EBM parameters are used, with economic
%% growth at 3% for 50 years.
%%
%% Dependencies: co2conc, bcconc, twoboxmodel, forcing
%% Data files:   histF.txt, RFother.txt, co2.txt
%% -----------------------------------------------------------------------

clear, close all

global RFflag F01 x01 taux1 m01 gr taum1 x1_PI x2_PI cs cd beta nu gamma tbc x1 tco2 x2 thist Fhist tpd Fpd t45 F45 t85 F85


RFflag = 2;

palexact = {'k','b','r'};
palapprox = {'k--','b--','r--'};

taum2list = [20 50 100]; 

%% economy parameters
gr = 0.03; 

%% emission parameters (CO2)
taux2 = 150; % years
x02 = 400; % ppm
m0 = 4.7; % ppm
x2_PI = 285; % ppm

%% emissions parameters (BC)
taux1 = 10/365; % 10 days, in years
x01 = 200e6; % kg 
m01 = 8.6e9; % kg/year  
x1_PI = 32e6; 
F01 = 0.2; % W/m^2

taum1 = 10;

%% EBM input parameters
cs0 = 8.2; % W*yr / m^2.K
cd0 = 109;
ctot0 = cs0 + cd0;
cs = cs0; cd = cd0;
epsilon = 0.075; r = 1/epsilon;

gamma = 0.67; % W/m^2.K
nu = 1.28; % efficacy of ocean heat uptake
DeltaTECS = 3.1; % K

beta = 5.35*log(2)/DeltaTECS; % W/m^2.K

tlist = linspace(0,250,1000); 

Ts0 = 0.0; Td0 = 0.0;

%% ODE options
optionsc = odeset('RelTol',1e-2,'AbsTol',1e5,'MaxStep',1.0);
optionst = odeset('RelTol',1e-2,'AbsTol',[1e-2 1e-2],'MaxStep',1.0);

%% Load historical RF
[thist,Fhist] = textread('histF.txt');
mintime = min(thist); maxtime = max(thist);

%% Load RF scenarios
[tpd,Fpd,t45,F45,t85,F85] = textread('RFother.txt');

%% BC concentrations
[tbcfine,x1fine] = ode45(@bcconc,[0 2500-2014], x01, optionsc);
tbcfine = tbcfine + 2014;

tbc = min(tbcfine):max(tbcfine);
x1 = interp1(tbcfine,x1fine,tbc);

for taumcount = 1:3
    taum2 = taum2list(taumcount);
    
    [tco2,x2] = co2conc(gr,taum2);
    
    %% solve 2-box model
    [s,Y] = ode45(@twoboxmodel,[mintime 2500],[Ts0 Td0],optionst);
    
    Ts = Y(:,1); [Tsmax,indexmax] = max(Ts);
   
    Td = Y(:,2);
    
    %% compute forcing
    slist = mintime:2500;
    F = forcing(slist);
    
    %% Calculate parameters of EBM
    b1 = (beta + nu*gamma) / cs;
    b2 = nu*gamma / cs;
    b3 = gamma / cs;
    b4 = gamma / cs;
    
    %% taud and tau1, tau2
    tauD = cd*(beta+nu*gamma)/nu/gamma^2;
    tau1 = cd*(beta+nu*gamma)/beta/gamma;
    tau2 = cs/(beta+nu*gamma);
    
    %% Simulate approx
    epsilon = 1 / r;
    
    slist_zeroed = slist - min(slist);
    
    sl = linspace(min(slist_zeroed),max(slist_zeroed),5000);
    Fl = interp1(slist_zeroed,F,sl);       
        
    Tsest = NaN(numel(sl)-1,1);
    Tdest = NaN(numel(sl)-1,1);
    
    for i  = 1:numel(sl)-1
        si = sl(i);
        zi = sl(1:i); dzi = diff(sl(1:i+1));
        Fllisti = Fl(1:i);
        Fli = Fl(i);
        
        Tsesti = tau2/cs*(Fli + 1/tauD*exp(-si/tau1)*sum(exp(zi/tau1).*Fllisti.*dzi));
        Tdesti = epsilon*b3/cs/b1*(exp(-si/tau1)*sum(exp(zi/tau1).*Fllisti.*dzi));
        
        Tsest(i) = Tsesti;
        Tdest(i) = Tdesti;
    end
    
    %% Plot Fig 2
    
    sl_abs = sl + min(slist);
    
    figure(1), 
    subplot(2,2,1),
    plot(sl_abs,Fl,char(palexact(taumcount)), 'LineWidth', 1.0), hold on, ...
        xlabel('year'), ylabel('radiative forcing, F(t)  (W m^{-2})'),...
        xlim([1750 2200])
    
    subplot(2,2,2)
    plot(s,Ts, char(palexact(taumcount)), 'LineWidth', 1.0), hold on, ...
        plot(sl_abs(1:numel(sl)-1),Tsest, char(palapprox(taumcount)), 'LineWidth', 1.0), xlabel('year'), ylabel('global warming, T_s  (K)'),...
        xlim([1750 2200])
    
    subplot(2,2,3), 
    plot(s,Td, char(palexact(taumcount)), 'LineWidth', 1.0), hold on, ...
        plot(sl_abs(1:numel(sl)-1),Tdest, char(palapprox(taumcount)), 'LineWidth', 1.0), xlabel('year'), ylabel('deep-ocean temperature anomaly, T_d  (K)'),...
        xlim([1750 2200])
    
    subplot(2,2,4), 
    plot(s,gamma*(Ts-Td), char(palexact(taumcount)), 'LineWidth', 1.0), hold on, ...
        plot(sl_abs(1:numel(sl)-1),gamma*(Tsest-Tdest), char(palapprox(taumcount)), 'LineWidth', 1.5), xlabel('year'), ylabel('heat flux to deep ocean, \gamma(T_s-T_d) (W m^{-2}) '),...
        xlim([1750 2200])
    
end


subplot(2,2,1), ylim([-2.5 7])
leg = strcat('\tau_m=',num2str(taum2list'));
legend(leg,'Location', 'NorthWest'), legend('boxoff')

subplot(2,2,2), ylim([-0.5 4.5])

subplot(2,2,3), ylim([-0.1 2.5])

subplot(2,2,4), ylim([-0.5 1.5])

