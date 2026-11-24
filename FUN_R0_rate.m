% Calculate R0 (vectorized for S and R)
% Input: S (scalar or vector), R (scalar or vector), params (struct.)
% Output: R0 (scalar), I_survival(scalar)

function [R0,I_survival] = FUN_R0_rate(S,R, params)

rhoEta = params.rhoEta; % Lysis rate plasticity
rhoM = params.rhoM; % Maturation rate plasticity
lambda= params.lambda; % Invariance cost

eta0 = params.eta0; % Max lysis rate
r0 = params.r0; % Max maturation rate
phi = params.phi; % Adsorption rate
deltaV = params.deltaV; % Viral decay rate
deltaS = params.deltaS; % Cell death rate

omega = params.omega; % Mixing rate
K = params.K; % Monod half saturation constant
n = params.n; % Number of infected classes

% Calculate maturation rate, lysis rate and burst size
m = (1 - rhoM).*r0.*(1 - lambda.*(1 -rhoM)) + rhoM.*r0.*(1 - lambda.*(1 - rhoM)).*R./(R + K);
eta = (1 - rhoEta).*eta0 + rhoEta.*eta0.*R./(R + K);
beta = m./eta;

% Probability of survival of infected cells
I_survival = (eta.*n./(eta.*n + deltaS + omega)).^n;

% Reproductive number R0
R0 = beta.*phi.*S./(phi.*S + deltaV + omega).*I_survival;