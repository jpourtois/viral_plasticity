%% Author: Julie Pourtois
% Figure S7 

% Model parameters
params = FUN_params_lowS();
params.lambda = 0.5;

% Create vectors of rhoM and rhoEta that meet constraints rhoEta < rhoM
rhoM_range = 0:0.1:1;
rhoEta_range = 0:0.1:1;

[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

rhoM_grid = triu(rhoM_grid); 
rhoEta_grid = triu(rhoEta_grid); 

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

% Mixing rate
omega_range = 10.^(-1:0.1:0.5); 
[omega_max_rhoM, omega_max_rhoEta, omega_range_out] = FUN_comp_chemostat('omega', omega_range,y0,params);

% Resource influx
Rout_range = 10.^(-1:0.25:3); 
[Rout_max_rhoM, Rout_max_rhoEta, Rout_range_out] = FUN_comp_chemostat('Rout', Rout_range,y0,params);

% Adsorption rate
phi_range = 10.^(-11:0.25:-8);
[phi_max_rhoM, phi_max_rhoEta, phi_range_out] = FUN_comp_chemostat('phi', phi_range,y0,params);

% Max maturation rate
rmax_range = 10.^(1:0.25:3);
[rmax_max_rhoM, rmax_max_rhoEta, rmax_range_out] = FUN_comp_chemostat('r0', rmax_range,y0,params);

% Max lysis rate
etamax_range = 10.^(-1:0.2:1);
[etamax_max_rhoM, etamax_max_rhoEta, etamax_range_out] = FUN_comp_chemostat('eta0', etamax_range,y0,params);


%save("results/chemostat_constant_comp_results_v2")

%%
ftsize = 12;

figure;
subplot(2,3,1)
scatter(omega_range_out,omega_max_rhoM,'x','LineWidth', 1)
hold on 
scatter(omega_range_out,omega_max_rhoEta,'+','LineWidth', 1)
set(gca,"xscale","log")
xlabel('Mixing rate \omega (d^{-1})')
ylabel('Optimal value')
legend('Maturation plasticity \rho_m','Lysis plasticity \rho_\eta', 'Location','southwest')
legend boxoff
text(-0.2, 1.05, '(A)', 'Units', 'normalized','FontSize',ftsize);
ylim([0 1])
hold off

subplot(2,3,2)
scatter(Rout_range_out,Rout_max_rhoM,'x','LineWidth', 1)
hold on
scatter(Rout_range_out,Rout_max_rhoEta,'+','LineWidth', 1)
set(gca,"xscale","log")
xlabel('Outside resources R_{out} (nmol L^{-1})')
ylabel('Optimal value')
ylim([0 1])
xlim([min(Rout_range) max(Rout_range)])
legend('Maturation plasticity \rho_m','Lysis plasticity \rho_\eta', 'Location','southwest')
legend boxoff
text(-0.2, 1.05, '(B)', 'Units', 'normalized','FontSize',ftsize);
hold off

subplot(2,3,3)
scatter(etamax_range_out,etamax_max_rhoM,'x','LineWidth', 1)
hold on
scatter(etamax_range_out,etamax_max_rhoEta,'+','LineWidth', 1)
set(gca,"xscale","log")
xlabel('Max. lysis rate \eta_{max} (d^{-1})')
ylabel('Optimal value')
ylim([0 1])
legend('Maturation plasticity \rho_m','Lysis plasticity \rho_\eta', 'Location','southeast')
legend boxoff
text(-0.2, 1.05, '(C)', 'Units', 'normalized','FontSize',ftsize);
hold off

subplot(2,3,4)
scatter(phi_range_out,phi_max_rhoM,'x','LineWidth', 1)
hold on
scatter(phi_range_out,phi_max_rhoEta,'+','LineWidth', 1)
set(gca,"xscale","log")
xlabel('Adsorption rate \phi (L d^{-1})')
ylabel('Optimal value')
ylim([0 1])
legend('Maturation plasticity \rho_m','Lysis plasticity \rho_\eta', 'Location','southwest')
legend boxoff
text(-0.2, 1.05, '(D)', 'Units', 'normalized','FontSize',ftsize);
hold off

subplot(2,3,5)
scatter(rmax_range_out,rmax_max_rhoM,'x','LineWidth', 1)
hold on
scatter(rmax_range_out,rmax_max_rhoEta,'+','LineWidth', 1)
set(gca,"xscale","log")
xlabel('Max. maturation rate m_{max,abs} (d^{-1})')
ylabel('Optimal value')
ylim([0 1])
legend('Maturation plasticity \rho_m','Lysis plasticity \rho_\eta', 'Location','southwest')
legend boxoff
text(-0.2, 1.05, '(E)', 'Units', 'normalized','FontSize',ftsize);
hold off

