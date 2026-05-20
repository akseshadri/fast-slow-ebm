%% PaperFig6.m — Figure 6: Global warming from pulse emissions of CO2
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Verifies the approximate expression (Eq. 38) for the global warming
%% contribution from a single pulse emission of CO2.  Three pulse sizes
%% (m_pulse = 10, 50, 100 kg) are emitted at the present over a constant
%% baseline CO2 concentration of 400 ppm.  Two panels:
%%   (a) radiative forcing F(t) from the pulse, decaying via the CO2
%%       impulse response function of Joos et al. (2013),
%%   (b) global warming T_s(t): numerical integration (solid) vs.
%%       approximation (dashed).
%% The sensitivity of peak warming to pulse size is approximately
%% 6e-14 K per 100 kg CO2 (or ~2.2 mK/GtC), consistent with Ricke
%% and Caldeira (2014).
%%
%% Dependencies: co2concpulse, twoboxmodelpulse
%% Data files:   none
%% -----------------------------------------------------------------------

clear, close all

global cs cd beta nu gamma tco2 x2 k

palexact = {'k','b','r'};
palapprox = {'k--','b--','r--'};

m2list = [10 50 100]; 

%% Emissions parameters
v = 5.35; % W/m^2
mco20 = 400*9.5e14/120; % kg CO2 at present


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

tlist = linspace(0,250,1000); 

Ts0 = 0; Td0 = 0;

%% ODE options
optionsc = odeset('RelTol',1e-2,'AbsTol',1e5,'MaxStep',1.0);
optionst = odeset('RelTol',1e-4,'AbsTol',[1e-3 1e-3],'MaxStep',1.0);

for mcount = 1:3
    m2 = m2list(mcount);
    k = m2*v/mco20;
    
    [tco2,x2] = co2concpulse(m2);
    
    %% solve 2-box model
    [s,Y] = ode45(@twoboxmodelpulse,[0 100],[Ts0 Td0],optionst);
    
    Ts = Y(:,1); [Tsmax,indexmax] = max(Ts);
   
    Td = Y(:,2);
            
    %% Calculate parameters for slow coordinates
    b1 = (beta + nu*gamma) / cs;
    b2 = nu*gamma / cs;
    b3 = gamma / cs;
    b4 = gamma / cs;
    
    %% taud and tau1, tau2
    tauD = cd*(beta+nu*gamma)/nu/gamma^2;
    tau1 = cd*(beta+nu*gamma)/beta/gamma;
    tau2 = cs/(beta+nu*gamma);
    
    %% Approximation
    sl = linspace(min(s),max(s),1000);
    timp = sl - 0;
    imp = (0.276*exp(-timp/4.30)+0.282*exp(-timp/36.5)+0.224*exp(-timp/394)+0.217).*(sl>=0) + 0.*(sl<0);
    Fl = k*imp;
    
    Tsest = NaN(numel(sl)-1,1);
    for i = 1:numel(sl)-1
        si = sl(i);
        zi = sl(1:i); dzi = diff(sl(1:i+1));
        Fllisti = Fl(1:i);
        Fli = Fl(i);
        
        Tsesti = tau2/cs*(1/tau2*exp(-si/tau2)*sum(exp(zi/tau2).*Fllisti.*dzi) + 1/tauD*sum(Fllisti.*dzi));
        Tsest(i) = Tsesti;
    end
        
    %% Plot Fig 6
   
    figure(1), 
    subplot(1,2,1),
    plot(sl,Fl, char(palexact(mcount)), 'LineWidth', 1.0), hold on, ...
        xlabel('year from present'), ylabel('radiative forcing, F(t)  (W m^{-2})'),... 
        grid on, xlim([-2 50])
    
    subplot(1,2,2),
    plot(s,Ts,char(palexact(mcount)), 'LineWidth', 1.0), hold on, ...
        xlabel('year from present'), ylabel('global warming, T_s(t)  (K)'),...
        xlim([-2 50]), ylim([-0.1e-14 6e-14])
    plot(sl(1:numel(sl)-1),Tsest, char(palapprox(mcount)), 'LineWidth', 1.0)
    grid on
        
end

subplot(1,2,1), 
leg = strcat('m_p_u_l_s_e=',num2str(m2list'),' kg');
legend(leg,'Location', 'NorthEast'), legend('boxoff')

