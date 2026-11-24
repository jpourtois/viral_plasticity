% Define default parameter values
% Input: NA
% Output: parameter list

function params = FUN_params_lowS()

params.omega = 0.1; % per day
params.Rout = 100; %nmol per L
params.Sout = 10^7; % cells per L
params.mu = 1; % per day (higher for bacteria, lower for bigger cells)
params.K = 20; %nmol per L, usually a bit more than an order of magnitude smaller than Rout
params.epsilon = 6.4*10^(-8); %nmol per cell

params.phi = 7*10^(-9); % L per cell per day (Weitz et al. 2015)
params.eta0 = 2; % per day
params.r0 = 400; % per day
params.betaMax = 0; % virions

params.rhoM = 0;
params.rhoEta = 0;

params.lambda = 0; % Invariance cost

params.deltaS = 0.3; % per day
params.deltaV = 0.5; % per day

params.low_thresh = 10^(-7);
params.time_step = 0.1; 
params.tradeoff_linear = 1; % Shape of tradeoff

params.n = 20; %30 % Number of infected classes
params.m = 1; % Number of viruses

end
