% ODE for virus-free model

function [dndt] = FUN_ODE_RS(t,y,params)

omega = params.omega; % per day, up to 2.5 
Rout = params.Rout; %nmol per L
Sout = params.Sout; % cells per L
mu = params.mu; % per day (higher for bacteria, lower for bigger cells)
K = params.K; %nmol per L, usually a bit more than an order of magnitude smaller than Rout
epsilon = params.epsilon; %umol per cell

deltaS = params.deltaS; % per day

R = y(1);                           % Resources (1,1)
S = y(2);                           % Susceptible cells (1,1)

dRdt = omega.*(Rout - R) - epsilon.*mu.*S.*R./(R + K); %(1,1)
dSdt = omega.*(Sout - S) + mu.*S.*R./(R + K) - deltaS.*S; % (1,1)

dndt = [dRdt; dSdt];

end