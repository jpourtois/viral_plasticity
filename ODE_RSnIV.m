% Author: Julie Pourtois
% ODEs for full model
% Input: y vector of initial conditions [R S I1s I2s ... Ins V]
% Params: List of parameters

function [dndt] = ODE_RSnIV(t,y, params)

omega = params.omega; % per day, up to 2.5 
Rout = params.Rout; %umol per L
Sout = params.Sout; % cells per L
mu = params.mu; % per day (higher for bacteria, lower for bigger cells)
K = params.K; %umol per L, usually a bit more than an order of magnitude smaller than Rout
epsilon = params.epsilon; %umol per cell

r0 = params.r0; % virus production rate
phi = params.phi; % L per cell per day (Weitz et al. 2015)
eta0 = params.eta0; % per day
%beta0 = params.beta0; % virions

rhoM = params.rhoM; % Modulates rv
rhoEta = params.rhoEta; % Modulates eta
lambda = params.lambda;

deltaS = params.deltaS; % per day
deltaV = params.deltaV; % per day

n = params.n; % Number of infected cell class
m = params.m; % Number of viruses

%y(y < params.low_thresh) = 0;

R = y(1);                           % Resources (1,1)
S = y(2);                           % Susceptible cells (1,1)

IV_vec = y(3:end);                  % Vector with infected cells and viruses for all viruses
IV_mat = reshape(IV_vec, [m, n+1])';% Matrix with n+1 rows (infected + viruses) and m columns

I1 = IV_mat(1,:);                   % First stage of infected cells (1,m)
In_1 = IV_mat(1:(n - 1),:);         % First to n-1 stage of infected cells (n-1, m)
In = IV_mat(2:n,:);                 % Second to n stages of infected cells (n-1, m)
V = IV_mat(n+1,:);                  % Viruses (1,m)

m = (1 - rhoM).*r0.*(1 - lambda.*(1 -rhoM)) + rhoM.*r0.*(1 - lambda.*(1 -rhoM)).*R./(R + K);
eta = (1 - rhoEta).*eta0 + rhoEta.*eta0.*R./(R + K);
beta = m./eta;

dRdt = omega.*(Rout - R) - epsilon.*mu.*S.*R./(R + K); %(1,1)
dSdt = omega.*(Sout - S) + mu.*S.*R./(R + K) - sum(phi.*S.*V) - deltaS.*S; % (1,1)
dI1dt = phi.*S.*V - n.*eta.*I1 - deltaS.*I1 - omega.*I1; %(1, m)
dIndt = n.*eta.*(In_1 - In) - deltaS.*In - omega.*In; %(n-1,m)
dVdt = beta.*n.*eta.*In(end,:) - phi.*S.*V - deltaV.*V - omega.*V; %(1,m)

IV_dmat = [dI1dt; dIndt; dVdt];

dIV_vec = reshape(IV_dmat',[],1);

dndt = [dRdt; dSdt; dIV_vec];

%dndt((y < params.low_thresh) & (dndt < 0)) = 0;

end
