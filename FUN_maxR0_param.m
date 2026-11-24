% Get plasticity that maximizes R0 across parameter values
% Input: param_name (string), param_range (vector), eqs(matrix), params
% (struct).
% Output: maxR0_rhoM (scalar), maxR0_rhoEta (scalar)

function [maxR0_rhoM, maxR0_rhoEta] = FUN_maxR0_param(param_name, param_range, eqs, params)

% Calculate R0 for different S and R and find R0-maximizing plasticity.

R_range = eqs(:,1); % nmol per L
S_range = eqs(:,2); % per L

rhoM_range = 0:0.01:1;
rhoEta_range = 0:0.01:1;

[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

% Create mask to get triangular matrices to avoid rhoEta > rhoM
lower_tri_mask = logical(tril(ones(size(rhoEta_grid)), -1));
rhoM_grid(lower_tri_mask) = NaN;
rhoEta_grid(lower_tri_mask) = NaN;

params.rhoM = rhoM_grid;
params.rhoEta = rhoEta_grid;

maxR0_rhoEta = zeros(length(R_range),1); 
maxR0_rhoM = zeros(length(R_range),1); 

for i = 1:length(S_range)

    S = S_range(i);  
    R = R_range(i);
    params.(param_name) = param_range(i);
    
    % RO
    [max_R0, idx_R0] = max(FUN_R0_rate(S, R, params),[],"all");

    maxR0_rhoEta(i) = rhoEta_grid(idx_R0);
    maxR0_rhoM(i) = rhoM_grid(idx_R0);

end
