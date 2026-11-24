%% Define parameters

% Plotting parameters
set(groot, 'DefaultLineLineWidth', 2.5); % Set line width
fntsz = 14; % Font size for figures
mycolors = slanCM('Blues',5); 

% Model parameters
params = FUN_params_lowS();
params.n = 20;


%% Analysis (a few seconds on MacBook Pro)

%%% Calculate R_0 over maturation rate plasticity rho_m for two different
%%% invariance costs

rhoM_range = 0:0.005:1; 
rhoEta_range = 0:0.005:1;

S = 10^6;
R_values = 10.^(-1:1:2); % Resource values considered

% Calculate R_0 over maturation rate plasticity rho_m 
% Invariance cost = 0

params.lambda = 0; % Invariance cost 

[R_grid,rhoM_grid]=meshgrid(R_values, rhoM_range); % Grid of R and rhoM

params.rhoM = rhoM_grid;
params.rhoEta = 0; % Assume lysis rate plasticity is 0

R0_rhoM = FUN_R0_rate(S, R_grid, params); % Calculate R0 across grids
[max_rhoM,index_max_rhoM] = max(R0_rhoM,[],1); % Get max R0

% Invariance cost = 0.5

params.lambda = 0.5; % Invariance cost 

[R_grid,rhoM_grid]=meshgrid(R_values, rhoM_range);

params.rhoM = rhoM_grid;
params.rhoEta = 0; 

R0_rhoM_cost = FUN_R0_rate(S, R_grid, params); % Calculate R0 across grids
[max_rhoM_cost,index_max_rhoM_cost] = max(R0_rhoM_cost,[],1); % Calculate max R0

% Calculate R_0 over lysis rate plasticity eta_m

params.lambda = 0; % Invariance cost (but does not matter)

[R_grid,rhoEta_grid]=meshgrid(R_values, rhoEta_range);

params.rhoM = 1; % Maturation rate plasticity
params.rhoEta = rhoEta_grid; % Lysis rate plasticity

R0_rhoEta = FUN_R0_rate(S, R_grid, params); % Calculate R0 across grids
[max_rhoEta,index_max_rhoEta] = max(R0_rhoEta,[],1); % Calculate max R0

%%% What plasticity values maximize R_0 across S and R?

R_range = 10.^(-2:0.05:3); % Resources, nmol per L
S_range = 10.^(4:0.05:9); % Susceptible hosts, per L

% Create grids of maturation rate and lysis rate plasticity
[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

% Create mask to get triangular matrices to avoid rhoEta > rhoM
lower_tri_mask = logical(tril(ones(size(rhoEta_grid)), -1));
rhoM_grid(lower_tri_mask) = NaN;
rhoEta_grid(lower_tri_mask) = NaN;

% Assign grids to parameter values
params.rhoM = rhoM_grid;
params.rhoEta = rhoEta_grid;

params.lambda = 0.5; % Intermediate invariance cost

% Store maturation rate and lysis rate plasticity that max R0
max_R0_rhoEta_SR = zeros(length(R_range), length(S_range)); 
max_R0_rhoM_SR = zeros(length(R_range), length(S_range)); 

% Calculate max R0 and R0-maximizing plasticity for different S and R
for i = 1:length(S_range)

    S = S_range(i); % Susceptible cell 

    for j = 1:length(R_range)
      
          R = R_range(j); % Resource density

         % Get max R0 and index across grids of rhoM and rhoEta
         [max_R0, idx_R0] = max(FUN_R0_rate(S, R, params),[],"all");

         % Store R0-maximizing plasticity
         max_R0_rhoEta_SR(j,i) = rhoEta_grid(idx_R0);
         max_R0_rhoM_SR(j,i) = rhoM_grid(idx_R0);

    end
end

%%% What plasticity values maximize R_0 across S and R?

lambda_range = 0:0.01:1; % Range of invariance cost

[lambda_grid,R_grid]=meshgrid(lambda_range, R_range);

params.rhoM = rhoM_grid; % Maturation plasticity grid
params.rhoEta = rhoEta_grid; % Lysis plasticity grid

% Store maturation rate and lysis rate plasticity that max R0
max_R0_rhoEta_Rlambda = zeros(length(R_range), length(lambda_range)); 
max_R0_rhoM_Rlambda = zeros(length(R_range), length(lambda_range)); 

% Calculate max R0 and R0-maximizing plasticity for different R and lambda
for i = 1:length(lambda_range)

    params.lambda = lambda_range(i); % Invariance cost

    for j = 1:length(R_range)
      
         R = R_range(j); % Resource density

         % Get max R0 and index across grids of rhoM and rhoEta
         [max_R0, idx_R0] = max(FUN_R0_rate(10^6, R, params),[],"all");

          % Store R0-maximizing plasticity
         max_R0_rhoEta_Rlambda(j,i) = rhoEta_grid(idx_R0);
         max_R0_rhoM_Rlambda(j,i) = rhoM_grid(idx_R0);

    end
end

%% Figure

figure;

ax(1) = subplot(2,3,1);
plot(rhoM_range, R0_rhoM)
hold on
scatter(rhoM_range(index_max_rhoM), max_rhoM, 100,'xr', 'Linewidth',1.5)
colororder(ax(1),mycolors(2:5,:))
xlabel('Maturation rate plasticity, $\rho_m$','Interpreter', 'latex', "FontSize",fntsz)
ylabel('$\mathcal{R}_0$', 'Interpreter', 'latex', "FontSize",fntsz + 2)
ylim([0 2.3])
text(0.75, 0.9, '$\lambda = 0$', 'Units', 'normalized','FontSize',fntsz,'Interpreter', 'latex');
legend('R = ' + string(R_values), 'Location','southwest','Interpreter', 'latex','FontSize',fntsz-3)
legend boxoff
text(-0.25, 1, '(A)', 'Units', 'normalized','FontSize',fntsz);
hold off

ax(2) = subplot(2,3,2);
plot(rhoM_range, R0_rhoM_cost)
hold on
scatter(rhoM_range(index_max_rhoM_cost), max_rhoM_cost, 100,'xr', 'Linewidth',1.5)
colororder(ax(2),mycolors(2:5,:))
xlabel('Maturation rate plasticity, $\rho_m$','Interpreter', 'latex', "FontSize",fntsz)
ylabel('$\mathcal{R}_0$', 'Interpreter', 'latex', "FontSize",fntsz + 2)
ylim([0 2])
text(0.7, 0.9, '$\lambda = 0.5$', 'Units', 'normalized','FontSize',fntsz,'Interpreter', 'latex');
legend('R = ' + string(R_values), 'Location','southwest','Interpreter', 'latex','FontSize',fntsz-3)
legend boxoff
text(-0.25, 1, '(B)', 'Units', 'normalized','FontSize',fntsz);
hold off

ax(3) = subplot(2,3,3);
plot(rhoEta_range, R0_rhoEta)
hold on
scatter(rhoEta_range(index_max_rhoEta), max_rhoEta, 100,'xr', 'Linewidth',1.5)
colororder(ax(3),mycolors(2:5,:))
xlabel('Lysis rate plasticity, $\rho_\eta$', 'Interpreter', 'latex', "FontSize",fntsz)
ylabel('$\mathcal{R}_0$', 'Interpreter', 'latex', "FontSize",fntsz + 2)
ylim([0 max(R0_rhoEta,[],"all")+1])
text(0.65, 0.9, '$0 \leq \lambda \leq 1$', 'Units', 'normalized', 'Interpreter', 'latex','FontSize',fntsz);
legend('R = ' + string(R_values), 'Location','northwest','Interpreter', 'latex','FontSize',fntsz-3)
legend boxoff
text(-0.25, 1, '(C)', 'Units', 'normalized','FontSize',fntsz);

ax(4) = subplot(2,3,4);
plot(R_range, max_R0_rhoM_SR(:,1), 'LineStyle','--', 'LineWidth',3)
hold on
plot(R_range, max_R0_rhoEta_SR(:,1), 'LineStyle',':')
%colororder(ax(4), 'gem')
set(gca,'xscale','log')
xlim([min(R_range) max(R_range)])
ylim([0 1.1])
xlabel('Resources, $R$  $(nmol$ $L^{-1}$)', "FontSize",fntsz, 'Interpreter', 'latex')
ylabel('$\mathcal{R}_0$-maximizing plasticity', "FontSize",fntsz, 'Interpreter', 'latex')
text(0.1, 0.9, '$\lambda = 0.5$', 'Units', 'normalized', 'Interpreter', 'latex','FontSize',fntsz);
text(-0.2, 1.1, '(D)', 'Units', 'normalized','FontSize',fntsz);
legend('Maturation rate plasticity, $\rho_{m}$','Lysis rate plasticity, $\rho_{\eta}$', ...
    'Interpreter', 'latex', 'Location','southeast','FontSize',fntsz-3)
legend boxoff
hold off

R_index = 1;
ax(5) = subplot(2,3,5);
plot(lambda_range, max_R0_rhoM_Rlambda(R_index,:), 'LineStyle','--', 'LineWidth',3)
hold on
plot(lambda_range, max_R0_rhoEta_Rlambda(R_index,:), 'LineStyle',':')
%colororder(ax(4), 'gem')
%set(gca,'xscale','log')
%xlim([min(R_range) max(R_range)])
ylim([0 1.1])
xlabel('Invariance cost, $\lambda$', "FontSize",fntsz, 'Interpreter', 'latex')
ylabel('$\mathcal{R}_0$-maximizing plasticity', "FontSize",fntsz, 'Interpreter', 'latex')
text(0.95,0.1, 'R = ' + string(R_range(R_index)) + ' $nmol$ $L^{-1}$', ...
    'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment','right', 'Interpreter', 'latex');
text(-0.2, 1.1, '(E)', 'Units', 'normalized','FontSize',fntsz);
legend('Maturation rate plasticity, $\rho_{m}$','Lysis rate plasticity, $\rho_{\eta}$', ...
    'Location','northwest','Interpreter', 'latex','FontSize',fntsz-3)
legend boxoff
hold off

R_index = 81;
ax(6) = subplot(2,3,6);
plot(lambda_range, max_R0_rhoM_Rlambda(R_index,:), 'LineStyle','--', 'LineWidth',3)
hold on
plot(lambda_range, max_R0_rhoEta_Rlambda(R_index,:), 'LineStyle',':')
%colororder(ax(4), 'gem')
%set(gca,'xscale','log')
%xlim([min(R_range) max(R_range)])
ylim([0 1.4])
xlabel('Invariance cost, $\lambda$', "FontSize",fntsz,'Interpreter', 'latex')
ylabel('$\mathcal{R}_0$-maximizing plasticity', "FontSize",fntsz,'Interpreter', 'latex')
text(0.95,0.1, 'R = ' + string(R_range(R_index)) + ' $nmol$ $L^{-1}$', ...
    'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment','right', 'Interpreter', 'latex');
text(-0.2, 1.1, '(F)', 'Units', 'normalized','FontSize',fntsz);
legend('Maturation rate plasticity, $\rho_{m}$','Lysis rate plasticity, $\rho_{\eta}$', ...
    'Location','northwest','Interpreter', 'latex','FontSize',fntsz-3)
legend boxoff
hold off
