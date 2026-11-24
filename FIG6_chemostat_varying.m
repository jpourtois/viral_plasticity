%% Author: Julie Pourtois
% Script creates Figure 6: Optimal plasticity in competition simulations in a variable environment.


%% Figure parameters

set(groot, 'DefaultLineLineWidth', 2);
set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultTextFontSize', 12);

mycolors = ['#00C489';'#FCDC4C';'#082A5B';'#27C0FE';'#082A5B';'#27C0FE'];
fntSize = 12;


%% What happens when you put two bacteria together with different omega - one long extinction event

% Model parameters
params = FUN_params_lowS();

params.phi = 5*10^(-11);
params.eta0 = 4;
params.r0 = 100;
params.deltaS = 0.03;

params.m = 2;
params.rhoM = [0 1];
params.rhoEta = [0 1];

%%% Example of extinction of invariant viruses during poor period.
t_vec_eg = [100 100 100]; % Period lengths
omega_vec_eg = [0.1 0 0.1]; % Mixing rates

% Simulation
y0 = FUN_makey0(100, 5*10^8, [10^9; 10^9],params.n,params.m); % Initial conditions

% Run ODE across periods with different mixing rates 
[y_out_eg, t_out_eg] = FUN_sim_n_omega(t_vec_eg, omega_vec_eg, y0, params);

% Add up all infected classes for plotting
y_out_RSIV_eg = FUN_sumI(y_out_eg, params);

% Calculate eta from R over time
R_eg = y_out_RSIV_eg(:,1);

m_eg = (1 - params.rhoM).*params.r0 + params.rhoM.*params.r0.*R_eg./(R_eg + params.K);
eta_eg = (1 - params.rhoEta).*params.eta0 + params.rhoEta.*params.eta0.*R_eg./(R_eg + params.K);
beta_eg = m_eg./eta_eg;

t_omega_vec_eg = 1:sum(t_vec_eg);
omegas_eg = repelem(omega_vec_eg, t_vec_eg);

%%% Competition between plastic and invariant viruses in different variable environments

% Long high-quality intervals
t_vec_long = [200 50 200 50 200];
omega_vec_long = [0.1 0 0.1 0 0.1];

params = FUN_params_lowS();

params.phi = 5*10^(-11);
params.eta0 = 4;
params.r0 = 100;
params.deltaS = 0.03;

params.m = 2;

y0 = FUN_makey0(100, 5*10^8, [10^10; 10^10],params.n,params.m);

params.rhoM = [0 1];
params.rhoEta = [0 1];

[y_out_long, t_out_long] = FUN_sim_n_omega(t_vec_long, omega_vec_long, y0, params);

y_out_RSIV_long = FUN_sumI(y_out_long, params);

% Calculate eta from R over time
R_long = y_out_RSIV_long(:,1);

m_long = (1 - params.rhoM).*params.r0 + params.rhoM.*params.r0.*R_long./(R_long + params.K);
eta_long = (1 - params.rhoEta).*params.eta0 + params.rhoEta.*params.eta0.*R_long./(R_long + params.K);
beta_long = m_long./eta_long;

t_omega_vec_long = 1:sum(t_vec_long);
omegas_long = repelem(omega_vec_long, t_vec_long);

% Short high-quality intervals
high_t = 100;
low_t = 50;
t_vec_short = [high_t low_t high_t low_t high_t low_t high_t low_t];

omega_vec_short = [0.1 0 0.1 0 0.1 0 0.1 0];

[y_out_short, t_out_short] = FUN_sim_n_omega(t_vec_short, omega_vec_short, y0, params);

y_out_RSIV_short = FUN_sumI(y_out_short, params);

% Calculate eta from R over time
R_short = y_out_RSIV_short(:,1);

m_short = (1 - params.rhoM).*params.r0 + params.rhoM.*params.r0.*R_short./(R_short + params.K);
eta_short = (1 - params.rhoEta).*params.eta0 + params.rhoEta.*params.eta0.*R_short./(R_short + params.K);
beta_short = m_short./eta_short;

t_omega_vec_short = 1:sum(t_vec_short);
omegas_short = repelem(omega_vec_short, t_vec_short);


%% Figure

figure;

subplot(3,1,1)
colororder(mycolors)
p = plot(t_out_eg,y_out_RSIV_eg, 'LineWidth', 2);
p(3).LineStyle = '--';
p(4).LineStyle = '--';
hold on
set(gca,'yscale','log')
plot([t_vec_eg(1) t_vec_eg(1)],[10^(-5) 10^12],'r--', 'LineWidth',1)
plot([t_vec_eg(1)+t_vec_eg(2) t_vec_eg(1)+t_vec_eg(2)],[10^(-5) 10^12],'r--','LineWidth',1)
xlabel('Time $(d)$', 'Interpreter','latex', 'FontSize',fntSize)
ylabel('Densities $(L^{-1})$', 'Interpreter','latex','FontSize',fntSize)
ylim([10^(-4) 10^12])
xlim([0 sum(t_vec_eg)])
text(0.5, 0.9, 'No mixing', 'Units', 'normalized', 'Color','red','HorizontalAlignment','center', 'Interpreter','latex');
text(-0.1, 1.05, '(A)', 'Units', 'normalized');
legend('Resources','Susceptible cells','Invariant infected cells ($\rho_m = 0$, $\rho_\eta = 0$)','Plastic infected cells ($\rho_m = 1$, $\rho_\eta = 1$)','Invariant viruses ($\rho_m = 0$, $\rho_\eta = 0$)','Plastic viruses ($\rho_m = 1$, $\rho_\eta = 1$)', ...
    'Location','eastoutside','FontSize',12, 'Interpreter','latex')
legend boxoff

subplot(6,2,5)
plot(t_omega_vec_long, omegas_long,'LineWidth', 2)
ylabel('Mixing rate $(d^{-1})$','Interpreter','latex','FontSize',12)
xlabel('Time $(d)$','Interpreter','latex','FontSize',12)
ylim([0 max(omegas_long)+0.2*max(omegas_long)])
text(-0.2, 1.05, '(B)', 'Units', 'normalized','FontSize',12);

subplot(6,2,7)
colororder(mycolors)
p = plot(t_out_long, eta_long,'LineStyle','-','LineWidth', 2);
p(1).Color = '#082A5B';
p(2).Color = '#27C0FE';
hold on
ylim([0 5])
ylabel('Lysis rate $(d^{-1})$','Interpreter','latex','FontSize',12)
xlabel('Time $(d)$','Interpreter','latex','FontSize',12)
legend('Invariant','Plastic','Interpreter','latex','FontSize',12)
hold off

subplot(3,2,5)
p = plot(t_out_long,y_out_RSIV_long,'LineWidth', 2);
p(3).LineStyle = '--';
p(4).LineStyle = '--';
hold on
set(gca,'yscale','log')
xlabel('Time $(d)$','Interpreter','latex','FontSize',12)
ylabel('Densities $(L^{-1})$','Interpreter','latex','FontSize',12)
ylim([10^(-4) 10^12])
xlim([0 sum(t_vec_long)])
lgnd = legend('Resources','Susceptible','Invariant infected cells ($\rho_m = 0$, $\rho_\eta = 0$)','Plastic infected cells ($\rho_m = 1$, $\rho_\eta = 1$)','Invariant viruses ($\rho_m = 0$, $\rho_\eta = 0$)','Plastic viruses ($\rho_m = 1$, $\rho_\eta = 1$)', ...
    'Location','southoutside','Orientation','horizontal',  'NumColumns',2,'Interpreter','latex','FontSize',12);
lgnd.Position(1) = 0.3;
lgnd.Position(2) = 0;
legend boxoff
hold off

subplot(6,2,6)
plot(t_omega_vec_short, omegas_short,'LineWidth', 2)
ylabel('Mixing rate $(d^{-1})$','Interpreter','latex','FontSize',12)
xlabel('Time $(d)$','Interpreter','latex','FontSize',12)
ylim([0 max(omegas_short)+0.2*max(omegas_short)])
text(-0.2, 1.05, '(C)', 'Units', 'normalized','FontSize',12);

subplot(6,2,8)
p = plot(t_out_short, eta_short,'LineStyle','-','LineWidth', 2);
p(1).Color = '#082A5B';
p(2).Color = '#27C0FE';
hold on
ylim([0 5])
ylabel('Lysis rate $(d^{-1})$','Interpreter','latex','FontSize',12)
xlabel('Time $(d)$','Interpreter','latex','FontSize',12)
legend('Invariant','Plastic','Interpreter','latex','FontSize',12)
hold off

subplot(3,2,6)
p = plot(t_out_short,y_out_RSIV_short,'LineWidth', 2);
p(3).LineStyle = '--';
p(4).LineStyle = '--';
hold on
set(gca,'yscale','log')
xlabel('Time $(d)$','Interpreter','latex','FontSize',12)
ylabel('Densities $(L^{-1})$','Interpreter','latex','FontSize',12)
ylim([10^(-4) 10^12])
xlim([0 sum(t_vec_short)])
hold off