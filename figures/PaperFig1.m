%% PaperFig1.m — Figure 1: Verification of eigenvalue approximations
%% -----------------------------------------------------------------------
%% Seshadri, A. K. (2016), "Fast-slow climate dynamics and peak global
%% warming", Climate Dynamics, doi:10.1007/s00382-016-3202-8
%%
%% Verifies the first-order perturbation approximations of the slow and
%% fast eigenvalues (Eqs. 19-20) against numerically computed eigenvalues
%% of the 2x2 system matrix A.  Eigenvalues are plotted as functions of
%% the ratio of heat capacities epsilon = c_s/c_d, for three values of
%% equilibrium climate sensitivity (T_2xCO2 = 1.8, 3.1, 6.1 K).
%% Crosses show the perturbation approximations; solid lines show the
%% numerical results from MATLAB's eig().
%%
%% Dependencies: none (self-contained)
%% Data files:   none
%% -----------------------------------------------------------------------

clear, close all

%% variables
epsilonlist = linspace(0.01,0.15,15);
DeltaTECSlist = [1.8 3.1 6.1];

%% 2-box model parameters

cs0 = 8.2; % W*yr / m^2.K
cd0 = 109;
ctot0 = cs0 + cd0;

gamma = 0.67; % W/m^2.K

nu = 1.28; % efficacy of ocean heat uptake

DeltaTECS = 3; % K

%% initialize matrices
d1 = NaN(3,10);
d2 = NaN(3,10);

l1 = NaN(3,10);
l2 = NaN(3,10);

for i = 1:3
    for j = 1:numel(epsilonlist)
        
        % assign parameters
        DeltaTECS = DeltaTECSlist(i);
        beta = 5.35*log(2)/DeltaTECS; % W/m^2.K
        
        epsilon = epsilonlist(j);
        r = 1/epsilon;
        cs = ctot0 / (1+r);
        cd = ctot0 - cs;
        
        % c1,c2,c3,c4
        c1 = (beta + nu*gamma)/cs;
        c2 = nu*gamma/cs;
        c3 = gamma/cs;
        c4 = gamma/cs;
        
        % assign matrices
        A0 = [-c1 c2; 0 0];
        A1 = [0 0; c3 -c4];
        
        A = A0+epsilon*A1;
        
        % calculate eigenvalues
        [v,d] = eig(A);
        d = diag(d); 
        d1(i,j) = d(2); d2(i,j) = d(1); 
        
        % approximate eigenvalues
        l1(i,j) = -epsilon*(c4-c2*c3/c1);
        l2(i,j) = -c1-epsilon*c2*c3/c1;
        
               
    end
        
end

%% Plot
palline = {'r','g','b'};
paldash = {'r+:','g+:','b+:'};

figure, 

for i = 1:3
    subplot(1,2,1), plot(epsilonlist,d1(i,:),char(palline(i))), hold on, ...
    subplot(1,2,2), plot(epsilonlist,d2(i,:),char(palline(i))), hold on, ...
end

for i = 1:3
    subplot(1,2,1), plot(epsilonlist,l1(i,:),char(paldash(i))), xlabel('ratio of heat capacities \epsilon'), ylabel('slow eigenvalue \lambda_1 (years^{-1})')
    subplot(1,2,2), plot(epsilonlist,l2(i,:),char(paldash(i))), xlabel('ratio of heat capacities \epsilon'), ylabel('fast eigenvalue \lambda_2 (years^{-1})')
end
    
subplot(1,2,2), leg = strcat('x_2_x_C_O_2 = ',num2str(DeltaTECSlist'),' K');...
    legend(leg, 'Location','SouthEast'), legend('boxoff')
