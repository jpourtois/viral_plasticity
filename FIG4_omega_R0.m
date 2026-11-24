% This figure shows how R0-maximizing plasticity change as we vary one
% parameter at a time.

% Figure settings
set(groot, 'DefaultLineLineWidth', 2.5);
set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultTextFontSize', 12);

% Model parameters
params = FUN_params_lowS();

params.n = 20;
params.m = 1;
params.lambda = 0.5;


%% Analysis

% Calculate R0 for different S and R achieved through variation in omega.

omega_range = 10.^(-2:0.05:1);
omega_eq = zeros([length(omega_range), 2]); % Store S and R equi values

for i = 1:length(omega_range)

    params.omega = omega_range(i);
    
    omega_eq(i,:) = FUN_EQ_RS(params);

end

% Get plasticity that maximizes R0 across omega values
[omega_maxR0_rhoM, omega_maxR0_rhoEta] = FUN_maxR0_param('omega',omega_range, omega_eq, params);


%% Figure

nrow = 1;
ncol = 3;
ftsize = 12;

figure;

subplot(nrow,ncol,1)
plot(omega_range, omega_eq(:,1),'Color','black')
set(gca,'xscale','log')
set(gca,'yscale','log')
xlabel('Mixing rate $\omega$ $(d^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('Resources $R^*$ $(nmol$ $L^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylim([min(omega_eq(:,1)) max(omega_eq(:,1))*1.1])
text(-0.2, 1.05, '(A)', 'Units', 'normalized','FontSize',ftsize);

subplot(nrow,ncol,2)
plot(omega_range, omega_eq(:,2),'Color','black')
set(gca,'xscale','log')
set(gca,'yscale','log')
xlabel('Mixing rate $\omega$ $(d^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('Cell density $S^*$ $(cell$ $L^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
text(-0.2, 1.05, '(B)', 'Units', 'normalized','FontSize',ftsize);

subplot(nrow,ncol,3)
scatter(omega_range, omega_maxR0_rhoM,'x','LineWidth', 1)
hold on
scatter(omega_range, omega_maxR0_rhoEta,'+','LineWidth', 1)
set(gca,'xscale','log')
%set(gca,'yscale','log')
%title('Optimal \alpha for R_0')
xlabel('Mixing rate $\omega$ $(d^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('$\mathcal{R}_0$-optimal plasticity', "FontSize",ftsize,'Interpreter', 'latex')
ylim([0 1])
text(-0.2, 1.05, '(C)', 'Units', 'normalized','FontSize',ftsize);
legend('Maturation plasticity $\rho_m$','Lysis plasticity $\rho_\eta$', 'Location','southwest','Interpreter', 'latex', 'FontSize',11)
legend boxoff
hold off


