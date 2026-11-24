%% Define parameters

% Figure parameters
fntsz = 12; % Font size for figures

% Model parameters
params = FUN_params_lowS();

%% Analysis

%%% What is plasticity that maximizes invasion growth rate across S and R?
R_range = 10.^(-2:0.05:3); % Resources, nmol per L
S_range = 10.^(4:0.05:9); % Susceptible cells, per L
params.lambda = 0.5; % Intermediate invariance cost

rhoM_range = 0:0.01:1; % Maturation rate plasticity
rhoEta_range = 0:0.01:1; % Lysis rate plasticity

% Grids of plasticity
[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

% Create mask to get triangular matrices to avoid rhoEta > rhoM
lower_triangle_mask = logical(tril(ones(size(rhoM_grid)), -1));
rhoM_grid(lower_triangle_mask) = NaN;
rhoEta_grid(lower_triangle_mask) = NaN;

% Assign plasticity grids to parameter 
params.rhoM = rhoM_grid; 
params.rhoEta = rhoEta_grid;

% Store maturation and lysis rate plasticity that maximizes invasion growth
% rate
maxGrowth_rhoEta_SR = zeros(length(R_range), length(S_range)); 
maxGrowth_rhoM_SR = zeros(length(R_range), length(S_range)); 

for i = 1:length(S_range)

    S = S_range(i);

    for j = 1:length(R_range)

        R = R_range(j);
        % Calculate max invasion growth rate and index
        [max_rate, idx_rate] = max(FUN_V_growth(S, R,1, params),[],"all");

        maxGrowth_rhoEta_SR(j,i) = rhoEta_grid(idx_rate);
        maxGrowth_rhoM_SR(j,i) = rhoM_grid(idx_rate);

    end
end

%%% What is the plasticity that maximizes viral invasion growth across S and lambda?

R = params.K; % Resource density
S_range = 10.^(4:0.05:9); % Susceptible host density
lambda_range = 0:0.01:1; % Invariance cost

maxGrowth_rhoEta_Slambda = zeros(length(S_range), length(lambda_range)); 
maxGrowth_rhoM_Slambda = zeros(length(S_range), length(lambda_range)); 

for i = 1:length(S_range)

    S = S_range(i);

    for j = 1:length(lambda_range)
      
         params.lambda = lambda_range(j);

         % Calculate max invasion growth rate and index
         [max_rate, idx_rate] = max(FUN_V_growth(S, R, 1, params),[],"all");

         maxGrowth_rhoEta_Slambda(i,j) = rhoEta_grid(idx_rate);
         maxGrowth_rhoM_Slambda(i,j) = rhoM_grid(idx_rate);

    end
end


%%
% Create grids for plotting
[S_grid_left,R_grid]=meshgrid(S_range, R_range); % Create S and R grids
[lambda_grid,S_grid_right]=meshgrid(lambda_range, S_range);% Create lambda and S grids 

figure;
subplot(2,2,1)
surf(R_grid,S_grid_left,maxGrowth_rhoM_SR)
shading interp
set(gca,'xscale','log')
set(gca,'yscale','log')
xlim([min(R_range) max(R_range)])
ylim([min(S_range) max(S_range)])
clim([0 1])
cb = colorbar;
ylabel(cb, {'Growth-optimal maturation plasticity $\rho_m$'},'FontSize',fntsz-1, 'Rotation',270, 'Interpreter', 'latex');
view(2)
xlabel('Resources $R^*$ $(nmol$ $L^{-1}$)', "FontSize",fntsz, 'Interpreter', 'latex')
ylabel('Susceptible cells $S^*$ $(cell$ $L^{-1})$', "FontSize",fntsz, 'Interpreter', 'latex')
%subtitle('Optimal \kappa, \lambda = 0.5', "FontSize",fntsz)
text(-0.25, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);
hold on
line([params.K params.K], [min(S_range) max(S_range)], [1 1],'Color','red','LineStyle','--')
text(params.K, 7*10^3, 'K','Color','red','HorizontalAlignment','center','Interpreter', 'latex')
hold off


subplot(2,2,2)
surf(R_grid,S_grid_left,maxGrowth_rhoEta_SR)
shading interp
set(gca,'xscale','log')
set(gca,'yscale','log')
xlim([min(R_range) max(R_range)])
ylim([min(S_range) max(S_range)])
clim([0 1])
cb = colorbar;
ylabel(cb, 'Growth-optimal lysis plasticity $\rho_\eta$','FontSize',fntsz-1, 'Rotation',270, 'Interpreter', 'latex');
view(2)
xlabel('Resources $R^*$ $(nmol$ $L^{-1}$)', "FontSize",fntsz, 'Interpreter', 'latex')
ylabel('Susceptible cells $S^*$ $(cell$ $L^{-1}$)', "FontSize",fntsz, 'Interpreter', 'latex')
%subtitle('Optimal \alpha, \lambda = 0.5', "FontSize",fntsz)
text(-0.25, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz);
hold on
line([params.K params.K], [min(S_range) max(S_range)], [1 1],'Color','red','LineStyle','--')
text(params.K, 7*10^3, 'K','Color','red','HorizontalAlignment','center','Interpreter', 'latex')
hold off


subplot(2,2,3)
surf(S_grid_right,lambda_grid,maxGrowth_rhoM_Slambda)
shading interp
set(gca,'xscale','log')
%set(gca,'yscale','log')
xlim([min(S_range) max(S_range)])
ylim([min(lambda_range) max(lambda_range)])
clim([0 1])
cb = colorbar;
ylabel(cb, 'Growth-optimal maturation plasticity $\rho_m$','FontSize',fntsz-1, 'Rotation',270, 'Interpreter', 'latex');
view(2)
xlabel('Susceptible cells $S^*$ $(cell$ $L^{-1})$', "FontSize",fntsz, 'Interpreter', 'latex')
ylabel('Invariance cost $\lambda$', "FontSize",fntsz, 'Interpreter', 'latex')
%subtitle('Optimal \kappa, \lambda = 0.5', "FontSize",fntsz)
text(-0.25, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz, 'Interpreter', 'latex');
%hold on
%ine([params.K params.K], [min(S_range) max(S_range)], [1 1],'Color','red','LineStyle','--')
%text(0.7, 0, 'K', 'Units', 'normalized','FontSize',fntsz);

subplot(2,2,4)
surf(S_grid_right,lambda_grid,maxGrowth_rhoEta_Slambda)
shading interp
set(gca,'xscale','log')
%set(gca,'yscale','log')
xlim([min(S_range) max(S_range)])
ylim([min(lambda_range) max(lambda_range)])
clim([0 1])
cb = colorbar;
ylabel(cb, 'Growth-optimal lysis rate plasticity $\rho_\eta$','FontSize',fntsz-1, 'Rotation',270, 'Interpreter', 'latex');
view(2)
xlabel('Susceptible cells $S^*$ $(cell$ $L^{-1})$', "FontSize",fntsz,'Interpreter', 'latex')
ylabel('Invariance cost $\lambda$', "FontSize",fntsz,'Interpreter', 'latex')
%subtitle('Optimal \alpha, \lambda = 0.5', "FontSize",fntsz)
text(-0.25, 1.05, '(D)', 'Units', 'normalized','FontSize',fntsz,'Interpreter', 'latex');
%hold on
%line([params.K params.K], [min(S_range) max(S_range)], [1 1],'Color','red','LineStyle','--')

