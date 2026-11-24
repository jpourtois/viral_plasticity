%% Author: Julie Pourtois
% Figure S6: Effect of parameters in model with viruses

% Define parameters
params = FUN_params_lowS();
params.m = 1;

params.lambda = 0;
params.rhoM = 0;
params.rhoEta = 0;

params.maxT = 1000;

y0 = FUN_makey0(10, 10^7, 10,params.n,params.m); % Initital conditions

% Mixing rate
omega_range = 10.^(-2:0.25:1);
omega_eq = FUN_param_eq('omega', omega_range,y0,params);

% Cell influx
sout_range = 10.^(5:0.5:9);
sout_eq = FUN_param_eq('Sout', sout_range,y0,params);

% Resource influx
Rout_range = 10.^(-1:0.25:3);
Rout_eq = FUN_param_eq('Rout', Rout_range,y0,params);

% Cell growth rate
mu_range = 10.^(-1:0.1:1);
mu_eq = FUN_param_eq('mu', mu_range,y0,params);

% Adsorption rate
phi_range = 10.^(-11:0.25:-8);
phi_eq = FUN_param_eq('phi', phi_range,y0,params);

% Max maturation rate
rmax_range = 10.^(1:0.25:3);
rmax_eq = FUN_param_eq('r0', rmax_range,y0,params);

% Max lysis rate
etamax_range = 10.^(-1:0.2:1);
etamax_eq = FUN_param_eq('eta0', etamax_range,y0,params);
%%
save("../results/sensitivity_V_results")

%% Figure

load("../results/sensitivity_V_results.mat")

nrow = 5;
ncol = 3;

panel_hor = -0.28;
panel_ver = 1.05;

colororder("reef")
figure;
subplot(nrow,ncol,1)
scatter(omega_range,omega_eq(:,1),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^(-1) 10^3])
yticks([10^(-1) 1 10^1 10^2 10^3])
xlabel('Mixing rate \omega (d^{-1})')
ylabel('Resources (nmol L^{-1})')
text(panel_hor, panel_ver, '(A)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,2)
scatter(omega_range,omega_eq(:,2),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^5 10^8])
xlabel('Mixing rate \omega (d^{-1})')
ylabel('Susceptible hosts (L^{-1})')

subplot(nrow,ncol,3)
scatter(omega_range,omega_eq(:,end),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^6 10^10])
xlabel('Mixing rate \omega (d^{-1})')
ylabel('Viruses (L^{-1})')

subplot(nrow,ncol,4)
scatter(Rout_range,Rout_eq(:,1),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^(-1) 10^3])
xlim([min(Rout_range) max(Rout_range)])
xlabel('Outside resources R_{out} (L^{-1})')
ylabel('Resources (nmol L^{-1})')
text(panel_hor, panel_ver, '(B)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,5)
scatter(Rout_range,Rout_eq(:,2),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^5 10^8])
xlim([min(Rout_range) max(Rout_range)])
%ylim([min(Rout_eq(:,2)), max(Rout_eq(:,2))])
xlabel('Outside resources R_{out} (L^{-1})')
ylabel('Susceptible hosts (L^{-1})')

subplot(nrow,ncol,6)
scatter(Rout_range,Rout_eq(:,end),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^6 10^10])
%ylim([min(Rout_eq(:,2)), max(Rout_eq(:,2))])
xlim([min(Rout_range) max(Rout_range)])
xlabel('Outside resources R_{out} (L^{-1})')
ylabel('Viruses (L^{-1})')

subplot(nrow,ncol,7)
scatter(phi_range,phi_eq(:,1),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^(-1) 10^3])
xlabel('Adsorption rate \phi (L d^{-1})')
ylabel('Resources (nmol L^{-1})')
text(panel_hor, panel_ver, '(C)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,8)
scatter(phi_range,phi_eq(:,2),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^5 10^8])
%ylim([min(mu_eq(:,2)), max(mu_eq(:,2))])
xlabel('Adsorption rate \phi (L d^{-1})')
ylabel('Susceptible hosts (L^{-1})')

subplot(nrow,ncol,9)
scatter(phi_range,phi_eq(:,end),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^6 10^10])
%ylim([min(mu_eq(:,end)), max(mu_eq(:,end))])
xlabel('Adsorption rate \phi (L d^{-1})')
ylabel('Viruses (L^{-1})')

subplot(nrow,ncol,10)
scatter(rmax_range,rmax_eq(:,1),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^(-1) 10^3])
xlabel('Max. maturation rate m_{max,abs} (d^{-1})')
ylabel('Resources (nmol L^{-1})')
text(panel_hor, panel_ver, '(D)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,11)
scatter(rmax_range,rmax_eq(:,2),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^5 10^8])
%ylim([min(mu_eq(:,2)), max(mu_eq(:,2))])
xlabel('Max. maturation rate m_{max,abs} (d^{-1})')
ylabel('Susceptible hosts (L^{-1})')

subplot(nrow,ncol,12)
scatter(rmax_range,rmax_eq(:,end),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^6 10^10])
%ylim([min(mu_eq(:,end)), max(mu_eq(:,end))])
xlabel('Max. maturation rate m_{max,abs} (d^{-1})')
ylabel('Viruses (L^{-1})')

subplot(nrow,ncol,13)
scatter(etamax_range,etamax_eq(:,1),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^(-1) 10^3])
xlabel('Max lysis rate \eta_{max} (d^{-1})')
ylabel('Resources (nmol L^{-1})')
text(panel_hor, panel_ver, '(E)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,14)
scatter(etamax_range,etamax_eq(:,2),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^4 10^8])
%ylim([min(mu_eq(:,2)), max(mu_eq(:,2))])
xlabel('Max lysis rate \eta_{max} (d^{-1})')
ylabel('Susceptible hosts (L^{-1})')

subplot(nrow,ncol,15)
scatter(etamax_range,etamax_eq(:,end),'black','filled')
set(gca,'yscale','log')
set(gca,'xscale','log')
ylim([10^6 10^10])
%ylim([min(mu_eq(:,end)), max(mu_eq(:,end))])
xlabel('Max lysis rate \eta_{max} (d^{-1})')
ylabel('Viruses (L^{-1})')




