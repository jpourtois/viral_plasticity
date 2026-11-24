%% Author: Julie Pourtois
% Figure S5: Virus-free sensitivity analysis: Latin hypercube sampling
% Parameters of interest: omega, Sout, Rout, mu, K
maxT = 1000;

params = FUN_params_lowS();

% Define parameters' minimum in log10 space
pmin.omega = -2;
pmin.Rout = -1;
pmin.Sout = 6;
pmin.mu = -1;
pmin.K = -2;

pmin_vec = cell2mat(struct2cell(pmin));

% Define parameters' maximum in log10 space
pmax.omega = 1;
pmax.Rout = 4;
pmax.Sout = 9;
pmax.mu = 1;
pmax.K = 3;

pmax_vec = cell2mat(struct2cell(pmax));

% Calculate range
prange_vec = pmax_vec - pmin_vec;

% Number of samples for LHS
n_sample = 1000;

% Create matrices for min and mat compatible with lhs grid
pmin_mat = repmat(transpose(pmin_vec),n_sample,1);
prange_mat = repmat(transpose(prange_vec),n_sample,1);

% Generate LHS grid and transform using min and range for each param
rng(2025) % Set seed
lhs_grid = lhsdesign(n_sample, length(pmin_vec)); 
param_grid = pmin_mat + prange_mat.*lhs_grid;

% Save LHS parameters to params after transformation
omega_vec = 10.^param_grid(:,1);
Rout_vec = 10.^param_grid(:,2);
Sout_vec = 10.^param_grid(:,3); 
mu_vec = 10.^param_grid(:,4); 
K_vec = 10.^param_grid(:,5);

% Create vectors for R and S equilirium values
R_eq = zeros([n_sample 1]);
S_eq = zeros([n_sample 1]);

for i = 1:n_sample

    params.omega = omega_vec(i);
    params.Rout = Rout_vec(i);
    params.Sout = Sout_vec(i);
    params.mu = mu_vec(i);
    params.K = K_vec(i);

    [eqs] = FUN_EQ_RS(params);

    R_eq(i) = eqs(1);
    S_eq(i) = eqs(2);

end

%% Get correlation coefficient

corr(omega_vec,R_eq) % 0.15
corr(Sout_vec,R_eq) % 0.025
corr(Rout_vec,R_eq) % 0.65
corr(mu_vec,R_eq) % -0.16
corr(K_vec,R_eq) % 0.063

corr(omega_vec,S_eq) %- 0.030
corr(Sout_vec,S_eq) % -0.024
corr(Rout_vec,S_eq) % 0.56
corr(mu_vec,S_eq) % 0.13
corr(K_vec,S_eq) % -0.040

%% LHS figure
fntsz = 11; % Font size for figures
figure;

nrow = 5;
ncol = 2;

panel_hor = -0.25;
panel_ver = 1.05;

subplot(nrow,ncol,1)
scatter(omega_vec, R_eq,'k.')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Mixing rate $\omega$ ($d^{-1}$)','Interpreter','latex')
ylabel('Resources ($nmol$ $L^{-1}$)','Interpreter','latex')
text(panel_hor, panel_ver, '(A)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,2)
scatter(omega_vec, S_eq,'k.')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Mixing rate $\omega$ ($d^{-1}$)','Interpreter','latex')
ylabel('Cell density (cell/L)','Interpreter','latex')


subplot(nrow,ncol,3)
scatter(Rout_vec, R_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Resource influx $R_{out}$ ($nmol$ $L^{-1}$)','Interpreter','latex')
ylabel('Resources ($nmol$ $L^{-1}$)','Interpreter','latex')
text(panel_hor, panel_ver, '(B)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,4)
scatter(Rout_vec, S_eq, '.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Resource influx $R_{out}$ ($nmol$ $L^{-1}$)','Interpreter','latex')
ylabel('Cell density ($L^{-1}$)','Interpreter','latex')

subplot(nrow,ncol,5)
scatter(Sout_vec, R_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Cell influx $S_{out}$ ($L^{-1}$)','Interpreter','latex')
ylabel('Resources ($nmol$ $L^{-1}$)','Interpreter','latex')
text(panel_hor, panel_ver, '(C)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,6)
scatter(Sout_vec, S_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Cell influx $S_{out}$ ($L^{-1}$)','Interpreter','latex')
ylabel('Cell density ($L^{-1}$)','Interpreter','latex')

subplot(nrow,ncol,7)
scatter(mu_vec, R_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xticks([0.1 1 10])
xlim([0.1 10])
xlabel('Growth rate $\mu$ ($d^{-1}$)','Interpreter','latex')
ylabel('Resources ($nmol$ $L^{-1}$)','Interpreter','latex')
text(panel_hor, panel_ver, '(D)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,8)
scatter(mu_vec, S_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xticks([0.1 1 10])
xlim([0.1 10])
xlabel('Growth rate $\mu$ ($d^{-1}$)','Interpreter','latex')
ylabel('Cell density ($L^{-1}$)','Interpreter','latex')

subplot(nrow,ncol,9)
scatter(K_vec, R_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Half saturation constant K ($nmol$ $L^{-1}$)','Interpreter','latex')
ylabel('Resources ($nmol$ $L^{-1}$)','Interpreter','latex')
text(panel_hor, panel_ver, '(E)', 'Units', 'normalized','FontSize',fntsz);

subplot(nrow,ncol,10)
scatter(K_vec, S_eq,'.k')
set(gca, 'xscale','log')
set(gca, 'yscale','log')
xlabel('Half-saturation constant K ($nmol$ $L^{-1}$)','Interpreter','latex')
ylabel('Cell density ($L^{-1}$)','Interpreter','latex')