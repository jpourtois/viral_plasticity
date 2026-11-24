% Calculate virus-free equilibrium
% Input: params (struct.)
% Output: R and S equilibrium values (vector)
function [eqs] = FUN_EQ_RS(params)

omega = params.omega; % per day
Rout = params.Rout; % nmol per L
Sout = params.Sout; % cells per L
mu = params.mu; % per day (higher for bacteria, lower for bigger cells)
K = params.K; %umol per L, usually a bit more than an order of magnitude smaller than Rout
epsilon = params.epsilon; %nmol per cell
deltaS = params.deltaS; % per day

a = mu - omega - deltaS;
b = Rout*(omega + deltaS - mu) - K*(deltaS + omega) - epsilon*mu*Sout;
c = Rout*K*(omega + deltaS);

R1 = (-b + sqrt(b^2 - 4*a*c))/(2*a);
R2 = (-b - sqrt(b^2 - 4*a*c))/(2*a);

S1 = omega*Sout*(R1 + K)/(R1*(omega+deltaS-mu) + K*(omega + deltaS));
S2 = omega*Sout*(R2 + K)/(R2*(omega+deltaS-mu) + K*(omega + deltaS));

if S1 > 0 && R1 > 0
    eqs = [R1;S1];
elseif S2 > 0 && R2 > 0
    eqs = [R2;S2];
else 
    eqs = [0;0];
end

end