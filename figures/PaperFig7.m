%% PaperFig7.m — Figure 7: Time-lag between pulse emission and peak warming
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Plots isopleths (contour lines) of the time-lag t_wp (in years) between
%% a CO2 emission pulse and the resulting maximum warming, as a function of:
%%   x-axis: effective short atmospheric lifetime of CO2 (tau_CO2),
%%   y-axis: fast time-constant of the EBM (tau_2).
%% The relationship follows Eq. (41).  The effective short lifetime
%% tau_CO2 ranges from tau_C1*(1 + mu2/mu1) to tau_C2, capturing the
%% two fastest decay modes of the Joos et al. (2013) impulse response.
%% The fast time-constant tau_2 spans the CMIP5 range (1.7-5.5 years).
%% Mean time-lag estimate is ~9.8 years, consistent with Ricke and
%% Caldeira (2014).
%%
%% Dependencies: none (self-contained)
%% Data files:   heatcapacity.txt, betaandnu.txt
%% -----------------------------------------------------------------------

clear, close all

%% Input ranges

% read heat capacities and gamma
dat1 = textread('heatcapacity.txt');
cs = dat1(:,1); cd = dat1(:,2); gamma = dat1(:,3);

% read other parameters
dat2 = textread('betaandnu.txt');
beta = dat2(:,2); nu = dat2(:,3);

epsilon = cs./cd; 
tau2 = cs./(beta+nu.*gamma).*(1-epsilon.*nu.*gamma.^2./(beta+nu.*gamma).^2);

%% Min, max, tau_CO2
mu1 = 0.276; 
mu2 = 0.282;
tauC1 = 4.3;
tauC2 = 36.5;

mintauco2 = tauC1*(1+mu2/mu1);
maxtauco2 = tauC2; 

%% mu
mu = 1-0.441;

%% Simulate deltas

tauplist = linspace(mintauco2,maxtauco2,200);
tau2list = linspace(min(tau2),max(tau2),100);

deltas = NaN(numel(tauplist),numel(tau2list));

for i = 1:numel(tauplist)
    for j = 1:numel(tau2list)
        taup = tauplist(i);
        tau2j = tau2list(j);
        
        deltas(i,j) = taup/(taup/tau2j-1)*log((taup/tau2j-(1-mu))/mu);
    end
end

%% Plot
figure, 
[c,h] = contour(tauplist,tau2list,deltas','k'); 
clabel(c,h)
xlabel('effective short lifetime of CO_2, \tau_C_O_2 (years)'), ylabel('fast time-constant of EBM \tau_2 (years)')



