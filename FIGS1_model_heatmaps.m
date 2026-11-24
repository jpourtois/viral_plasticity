
params = FUN_params_lowS();
params.lambda = 0.5; % Invariance cost
R = params.K/10; % Resource denisty

rhoM_range = 0:0.001:1; % Maturation rate plasticity
rhoEta_range = 0:0.001:1; % Lysis rate plasticity

% Create plasticity grid
[rhoM_grid,rhoEta_grid]=meshgrid(rhoM_range, rhoEta_range);

params.rhoM = rhoM_grid;
params.rhoEta = rhoEta_grid;

[m,eta,beta] = FUN_eta_beta(R, params); % Calculate lysis rate and burst size 

lower_tri_mask = logical(tril(ones(size(rhoEta_grid)), -1)); % Create mask to remove rhoEta > rhoM

beta(lower_tri_mask) = NaN;
eta(lower_tri_mask) = NaN;

%% Panel B: 2 panel figure

fntsz = 13;

figure;

subplot(1,2,1)
surf(rhoM_grid,rhoEta_grid,beta)
shading interp
clim([20 200])
cb =colorbar;
%cb.Title.String = 'Burst size \beta';
ylabel(cb, 'Burst size $\beta$','FontSize',fntsz-1, 'Rotation',270, 'Interpreter','Latex');
view(2)
daspect([1 1 1])
hold on
%scatter3(i,j,max_gr,'r*')
xlabel('Maturation rate plasticity $\rho_{m}$', "FontSize",fntsz, 'Interpreter','Latex')
ylabel('Lysis rate plasticity $\rho_{\eta}$', "FontSize",fntsz, 'Interpreter','Latex')
%title('');
%subtitle('R = K/10, \lambda = 0.5', "FontSize",fntsz);
ax = gca;
ax.TitleHorizontalAlignment = 'center'; % Aligns main title
text(-0.2, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz-2);
text(0.55, 0.45, {'Longer latent period';'Higher burst size'}, 'Units', 'normalized', 'Rotation', 45,'FontSize',fntsz-2, 'HorizontalAlignment','center', 'Interpreter','Latex');
text(0.6, 0.07, {'Shorter latent period';'Lower burst size'}, 'Units', 'normalized','FontSize',fntsz-2, 'HorizontalAlignment','center', 'Interpreter','Latex');

subplot(1,2,2)
surf(rhoM_grid,rhoEta_grid,eta)
shading interp
clim([0.2 2])
cb =colorbar;
ylabel(cb, 'Lysis rate $\eta$ $(d^{-1}$)','FontSize',fntsz - 1,'Rotation',270,'Interpreter','Latex');
%cb.Title.String = 'Lysis rate \eta (d^{-1})';
view(2)
daspect([1 1 1])
hold on
%scatter3(i,j,max_gr,'r*')
xlabel('Maturation rate plasticity $\rho_{m}$', "FontSize",fntsz, 'Interpreter','Latex')
ylabel('Lysis rate plasticity $\rho_{\eta}$', "FontSize",fntsz, 'Interpreter','Latex')
%title('');
%subtitle('R = K/10, \lambda = 0.5', "FontSize",fntsz);
ax = gca;
ax.TitleHorizontalAlignment = 'center'; % Aligns main title
text(-0.2, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz-2);
text(0.55, 0.45, {'Longer latent period';'Higher burst size'}, 'Units', 'normalized', 'Rotation', 45,'FontSize',fntsz-2, 'HorizontalAlignment','center','Interpreter','Latex');
text(0.6, 0.07, {'Shorter latent period';'Lower burst size'}, 'Units', 'normalized','FontSize',fntsz-2, 'HorizontalAlignment','center','Interpreter','Latex');
