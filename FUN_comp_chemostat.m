% Find plasticity that leads to highest density in chemostat competition simulation

function [comp_max_rhoM, comp_max_rhoEta, param_range_out] = FUN_comp_chemostat(param_name, param_range,y0,params)

max_rhoEta = zeros([1 length(param_range)]);
max_rhoM = zeros([1 length(param_range)]);
S_result = zeros([1 length(param_range)]);
R_result = zeros([1 length(param_range)]);
V_result = zeros([1 length(param_range)]);

for i = 1:length(param_range)

    params.(param_name) = param_range(i);
    
    % Extinction threshold not necessary and increase run time
    %[t,y] = myode45(@(t,y) ODE_RSnIV(t,y,params),0,params.maxT,y0,params.low_thresh,params,[]);
    [t,y] = ode45(@(t,y) ODE_RSnIV(t,y,params), 0:params.maxT, y0);
    y_sum = FUN_sumI(y, params);
    [max_y, idx_y] = max(y_sum(end,(end-params.m + 1):end),[],"all");
    

    max_rhoEta(i) = params.rhoEta(idx_y);
    max_rhoM(i) = params.rhoM(idx_y);
    V_result(i) = max_y;
    S_result(i) = y_sum(end,2);
    R_result(i) = y_sum(end,1);

end

% Only keep the parameters where viruses do not go extinct
param_range_out = param_range(V_result > 1);
comp_max_rhoEta = max_rhoEta(V_result > 1);
comp_max_rhoM = max_rhoM(V_result > 1);


end
