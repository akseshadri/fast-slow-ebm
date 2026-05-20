function dy = twoboxmodel(t,y)

global RFflag F01 x01 x2_PI cs cd beta nu gamma tbc x1 tco2 x2 thist Fhist t45 F45 t85 F85

% concentration at time t
if t <= 2014,
    F = interp1(thist,Fhist,t);
else
    % concentration at time t
    x1_t = interp1(tbc,x1,t);
    x2_t = interp1(tco2,x2,t);
    
    % radiative forcing at time t
    F2_t = 5.35*log(x2_t/x2_PI);
    F1_t = F01*x1_t/x01;
    
    if RFflag == 1,
        Fothers_t = interp1(tpd,Fpd,t);
    else
        Fothers_t = interp1(t45,F45,t);
    end
    
    F = F1_t + F2_t + Fothers_t;
end



dy = zeros(2,1);    % a column vector
dy(1) = -(beta+nu*gamma)/cs*y(1) + nu*gamma/cs*y(2) + F/cs;
dy(2) = gamma/cd*y(1) - gamma/cd*y(2);
