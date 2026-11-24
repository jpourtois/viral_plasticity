% Calculate viral growth at invasion
% Input: S,R,t,params
% Output: growth, growth rate

function [growth,growth_rate] = FUN_V_growth(S,R,t, params)

rhoEta = params.rhoEta;
rhoM = params.rhoM;
lambda = params.lambda;

omega = params.omega;
K = params.K;

phi = params.phi;
eta0 = params.eta0;
r0 = params.r0;
betaMax = params.betaMax;

n = params.n;

deltaS = params.deltaS;
deltaV = params.deltaV;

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

    beta = min(beta, betaMax);

end

I_survival = (eta.*n./(eta.*n + deltaS + omega)).^n;
%I_survival = exp(-(deltaB + omega)*(1./eta));
cycle_length = 1./(phi.*S) + 1./eta;

growth = (beta.*phi.*S./(phi.*S + deltaV + omega).*I_survival).^(t./cycle_length);

growth_rate = log(beta.*phi.*S./(phi.*S + deltaV + omega).*I_survival)./cycle_length;