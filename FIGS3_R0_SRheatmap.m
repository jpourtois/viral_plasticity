%% Author: Julie Pourtois
% Figure S3

%% Define parameters

% Plotting parameters
mycolors = slanCM('Blues',5);
fntsz = 14; % Font size for figures

% Model parameters
params = FUN_params_lowS();
params.lambda = 0.5;

%% Analysis (a few seconds)
% What is optimal plasticity across S and R?

R_range = 10.^(-2:0.05:3); % Resource density, nmol per L
S_range = 10.^(4:0.05:9); % Susceptible host density, per L

[S_grid,R_grid]=meshgrid(S_range, R_range);

rhoM_range = 0:0.005:1; % Maturation rate plasticity
rhoEta_range = 0:0.005:1; % Lysis rate plasticity

% Create plasticity grid
[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

% Create mask to avoid rhoEta > rhoM
lower_tri_mask = logical(tril(ones(size(rhoEta_grid)), -1));
rhoM_grid(lower_tri_mask) = NaN;
rhoEta_grid(lower_tri_mask) = NaN;

params.rhoM = rhoM_grid;
params.rhoEta = rhoEta_grid;

% Store R0-maximizing plasticity
R0_rhoM = zeros(length(R_range), length(S_range)); 
R0_rhoEta = zeros(length(R_range), length(S_range)); 

for i = 1:length(S_range)

    S = S_range(i);

    for j = 1:length(R_range)
      
        R = R_range(j);

         [max_R0, idx_R0] = max(FUN_R0_rate(S, R, params),[],"all");

         R0_rhoM(j,i) = rhoM_grid(idx_R0);
         R0_rhoEta(j,i) = rhoEta_grid(idx_R0);
         
    end
end

%% Figure
figure;

subplot(1,2,1)
surf(R_grid,S_grid,R0_rhoM)
shading interp
set(gca,'xscale','log')
set(gca,'yscale','log')
xlim([min(R_range) max(R_range)])
ylim([min(S_range) max(S_range)])
cb = colorbar;
view(2)
xlabel('Resources $R^*$ $(nmol$ $L^{-1})$', "FontSize",fntsz, 'Interpreter','Latex')
ylabel('Susceptible cells $S^*$ $(cell$ $L^{-1})$', "FontSize",fntsz, 'Interpreter','Latex')
ylabel(cb, '$\mathcal{R}_0$-optimal maturation plasticity $\rho_m$','FontSize',fntsz-1, 'Rotation',270,'Interpreter','Latex');
text(-0.25, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);

subplot(1,2,2)
surf(R_grid,S_grid,R0_rhoEta)
shading interp
set(gca,'xscale','log')
set(gca,'yscale','log')
xlim([min(R_range) max(R_range)])
ylim([min(S_range) max(S_range)])
cb = colorbar;
view(2)
xlabel('Resources $R^*$ $(nmol$ $L^{-1})$', "FontSize",fntsz,'Interpreter','Latex')
ylabel('Susceptible cells $S^*$ $(cell$ $L^{-1})$', "FontSize",fntsz,'Interpreter','Latex')
ylabel(cb, '$\mathcal{R}_0$-optimal lysis plasticity $\rho_\eta$','FontSize',fntsz-1, 'Rotation',270,'Interpreter','Latex');
text(-0.25, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz);
