function dy = twoboxmodelpulse(t,y)

global cs cd beta nu gamma k

%% radiative forcing

if t >= 0,
    imp = (0.276*exp(-(t-0)/4.30)+0.282*exp(-(t-0)/36.5)+0.224*exp(-(t-0)/394)+0.217);
else
    imp = 0;
end

F = k*imp; 

dy = zeros(2,1);    % a column vector
dy(1) = -(beta+nu*gamma)/cs*y(1) + nu*gamma/cs*y(2) + F/cs;
dy(2) = gamma/cd*y(1) - gamma/cd*y(2);
