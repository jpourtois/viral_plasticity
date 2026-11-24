%% Visualize dynamics 

params = FUN_params_lowS();
params.n = 3;

params.lambda = 0.5;

% Create vectors of rhoM and rhoEta that meet constraints rhoEta < rhoM
rhoM_range = 0:0.1:0.2;
rhoEta_range = 0:0.1:0.2;

[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

rhoM_grid = triu(rhoM_grid); 
rhoEta_grid = triu(rhoEta_grid); 

% lower_triangle_mask = logical(tril(ones(size(rhoM_grid)), -1));
% rhoM_grid(lower_triangle_mask) = NaN;
% rhoEta_grid(lower_triangle_mask) = NaN;

rhoM = reshape(rhoM_grid,1,[]);
rhoEta = reshape(rhoEta_grid,1,[]);

rhoM_vec = [0,rhoM(~(rhoM == 0 & rhoEta == 0))];
rhoEta_vec = [0,rhoEta(~(rhoM == 0 & rhoEta == 0))];

params.rhoM = rhoM_vec;
params.rhoEta = rhoEta_vec;
params.m = length(params.rhoEta);

% Initial conditions
y0 = FUN_makey0(10, 10^7, repmat(10^7, params.m, 1), params.n, params.m);
params.maxT = 3000;
params.low_thresh = 10^(-1);

[t, y] = ode45(@(t, y) ODE_RSnIV(t, y, params), [0 params.maxT], y0);
y_sum = FUN_sumI(y, params);

[t,y] = myode45(@(t,y) ODE_RSnIV(t,y,params),0,params.maxT,y0,10^(-3),params,[]);
y_sum = FUN_sumI(y, params);
%%
figure;
subplot(1,3,1)
plot(t,y)
ylim([10^(-10) 10^11])
set(gca,'yscale','log')

subplot(1,3,2)
scatter(rhoM_vec, rhoEta_vec, [], log10(y_sum(end,(end-params.m + 1):end))','filled')
colorbar

[max_y, idx_y] = max(y_sum(end,(end-params.m + 1):end),[],"all");
max_rhoEta = rhoEta_vec(idx_y);
max_rhoM = rhoM_vec(idx_y);