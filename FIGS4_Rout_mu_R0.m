% This figure shows how R0-maximizing plasticity change as we vary one
% parameter at a time.

% Figure settings
set(groot, 'DefaultLineLineWidth', 2.5);
set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultTextFontSize', 12);

%% Analysis

% Calculate R0 for different S and R achieved through variation in Rout.

params = FUN_params_lowS();
params.lambda = 0.5;

Rout_range = 10.^(-1:0.05:4);
Rout_eq = zeros([length(Rout_range), 2]);

for i = 1:length(Rout_range)

    params.Rout = Rout_range(i);
    
    Rout_eq(i,:) = FUN_EQ_RS(params); % Get S and R equi values

end

% R0-maximizing plasticity across R_out
[Rout_maxR0_rhoM, Rout_maxR0_rhoEta] = FUN_maxR0_param('Rout',Rout_range, Rout_eq, params);


% Calculate R0 for different S and R achieved through variation in mu.

params = FUN_params_lowS(); % Reset parameters
params.lambda = 0.5;

mu_range = 10.^(-0.5:0.01:1);
mu_eq = zeros([length(mu_range), 2]);

for i = 1:length(mu_range)

    params.mu = mu_range(i);
    
    mu_eq(i,:) = FUN_EQ_RS(params); % Get S and R equi values

end

% R0-maximizing plasticity across mu
[mu_maxR0_rhoM, mu_maxR0_rhoEta] = FUN_maxR0_param('mu',mu_range, mu_eq, params);


%% Figure

nrow = 2;
ncol = 3;
ftsize = 12;

label_xpos = -0.25;

figure;

subplot(nrow,ncol,1)
plot(Rout_range, Rout_eq(:,1),'Color','black')
set(gca,'xscale','log')
set(gca,'yscale','log')
xlabel('Outside resource $R_{out}$ $(nmol$ $L^{-1}$)', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('Resources $R^*$ $(nmol$ $L^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylim([min(Rout_eq(:,1)) max(Rout_eq(:,1))*1.1])
xlim([10^(-1) 10^4])
text(label_xpos, 1.05, '(A)', 'Units', 'normalized','FontSize',ftsize);

subplot(nrow,ncol,2)
plot(Rout_range, Rout_eq(:,2),'Color','black')
set(gca,'xscale','log')
set(gca,'yscale','log')
xlabel('Outside resource $R_{out}$ $(nmol$ $L^{-1}$)', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('Cell density $S^*$ $(cell$ $L^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
xlim([10^(-1) 10^4])
text(label_xpos, 1.05, '(B)', 'Units', 'normalized','FontSize',ftsize);

subplot(nrow,ncol,3)
scatter(Rout_range, Rout_maxR0_rhoM,'x','LineWidth', 1)
hold on
scatter(Rout_range, Rout_maxR0_rhoEta,'+','LineWidth', 1)
set(gca,'xscale','log')
xlabel('Outside resource $R_{out}$ $(nmol$ $L^{-1}$)', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('$\mathcal{R}_0$-optimal plasticity', "FontSize",ftsize,'Interpreter', 'latex')
ylim([0 1])
xlim([10^(-1) 10^4])
text(label_xpos, 1.05, '(C)', 'Units', 'normalized','FontSize',ftsize);
legend('Maturation plasticity $\rho_m$','Lysis plasticity $\rho_\eta$', 'Location','southwest','Interpreter', 'latex', 'FontSize',11)
legend boxoff
hold off

subplot(nrow,ncol,4)
plot(mu_range, mu_eq(:,1),'Color','black')
set(gca,'xscale','log')
set(gca,'yscale','log')
xlabel('Max. host growth rate $\mu_{max}$ $(d^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('Resources $R^*$ $(nmol$ $L^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylim([min(mu_eq(:,1)) max(mu_eq(:,1))*1.1])
text(label_xpos, 1.05, '(D)', 'Units', 'normalized','FontSize',ftsize);

subplot(nrow,ncol,5)
plot(mu_range, mu_eq(:,2),'Color','black')
set(gca,'xscale','log')
set(gca,'yscale','log')
xlabel('Max. host growth rate $\mu_{max}$ $(d^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('Cell density $S^*$ $(cell$ $L^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
text(label_xpos, 1.05, '(E)', 'Units', 'normalized','FontSize',ftsize);

subplot(nrow,ncol,6)
scatter(mu_range, mu_maxR0_rhoM,'x','LineWidth', 1)
hold on
scatter(mu_range, mu_maxR0_rhoEta,'+','LineWidth', 1)
set(gca,'xscale','log')
%set(gca,'yscale','log')
%title('Optimal \alpha for R_0')
xlabel('Max. host growth rate $\mu_{max}$ $(d^{-1})$', "FontSize",ftsize,'Interpreter', 'latex')
ylabel('$\mathcal{R}_0$-optimal plasticity', "FontSize",ftsize,'Interpreter', 'latex')
ylim([0 1])
text(label_xpos, 1.05, '(F)', 'Units', 'normalized','FontSize',ftsize);
legend('Maturation plasticity $\rho_m$','Lysis plasticity $\rho_\eta$', 'Location','southwest','Interpreter', 'latex', 'FontSize',11)
legend boxoff
hold off
