% Calculate m, eta and beta 

function [m,eta,beta] = FUN_eta_beta(R, params)

rhoEta = params.rhoEta;
rhoM = params.rhoM;
lambda = params.lambda;

K = params.K;
eta0 = params.eta0;
r0 = params.r0;
betaMax = params.betaMax;

if params.tradeoff_linear == 1

    m = (1 - rhoM).*r0.*(1 - lambda.*(1 -rhoM)) + rhoM.*r0.*(1 - lambda.*(1 -rhoM)).*R./(R + K);
    eta = (1 - rhoEta).*eta0 + rhoEta.*eta0.*R./(R + K);
    beta = m./eta;

else

    m = (1 - rhoM).*r0.*rhoM.^lambda + rhoM.*r0.*rhoM.^lambda.*R./(R + K);
    eta = (1 - rhoEta).*eta0 + rhoEta.*eta0.*R./(R + K);
    beta = m./eta;

end

if betaMax > 0

    beta = min(beta, params.betaMax);

end

end