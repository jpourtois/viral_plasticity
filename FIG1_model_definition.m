
%% Author: Tapan Goel
% Date: 09/02/2026
% Modified from FIG_model_v3.m

% Script creates the following plots:
% 1. maturation rate as a function of resources for different levels of
% plasticity, without cost
% 2. lysis rate as a function of resource for different levels of
% plasticity, without cost
% 3. burst size at different levels of plasticity, without cost
% 4. maximum maturation rate as a function of cost, for different
% plasticities

%% 1. Maturation rate as a function of resources, different levels of plasticity

R = logspace(-2,4,51); %Resources in nM
K = 20; % Half-saturation constant for nutrient uptake in nM
mat_max = 400; % Maximial mautration rate when no cost to decoupling in per day
mat_plasticity = [0, .75, 1]; % degree of plasticity in maturation rate


color_mat_plasticity = [0; .5; .75]*[1 1 1]; %% linecolors for different levels of maturation rate plasticity

f(1) = figure('Position', [100   100   800   600]);
ax(1) = subplot(2,2,1);%axes;

for i  = 1:length(mat_plasticity)

    mat_rate = (1-mat_plasticity(i))*(mat_max) + mat_plasticity(i)*mat_max.*(R)./(R+K);
    
    loglog(R, mat_rate, LineWidth= 3, Color= color_mat_plasticity(i,:), LineStyle= '-', DisplayName= sprintf("$\\rho_m = %.1f$",mat_plasticity(i))); hold on;

end


ax(1).XTick = [0 K/100 K 100*K];
ax(1).XTickLabel = {'$0$','$0.01K$', '$K$', '$100K$'};
ax(1).YTick = [0 mat_max/100 mat_max];
ax(1).YTickLabel = {'$0$','$0.01m_{\mathrm{max}}$' ,'$m_{\mathrm{max}}$'};

ax(1).XLabel.String = 'Resources, R';
ax(1).YLabel.String = 'Maturation rate, m';

%ax(1).YLabel.Units = 'normalized';

text(-0.45,1,'(A)', 'Units', 'normalized')

ax(1) = plotformat(ax(1));


%% 2. Latent Period as a function of resources, different levels of plasticity
R = logspace(-2,4,51); %Resources in nM
K = 20; % Half-saturation constant for nutrient uptake in nM
lysis_max = 2; % maximum lysis rate per day
lysis_plasticity = [0, .5, 1]; % degree of plasticity in lysis rate

style_lysis_plasticity = {'-';'--';':'}; % line styles for different levels of lysis rate plasticity

%f(2) = figure('Position', [100     100   600   400]);
ax(2) = subplot(2,2,2);%axes;

for i  = 1:length(lysis_plasticity)

    lysis_rate = (1-lysis_plasticity(i))*(lysis_max) + lysis_plasticity(i)*lysis_max.*(R)./(R+K);
    
    loglog(R, 1./lysis_rate, LineWidth= 3, Color= 'k', LineStyle= style_lysis_plasticity{i}, DisplayName= sprintf("$\\rho_\\eta = %.1f$",lysis_plasticity(i))); hold on;

end

yline(1/.03,':','LineWidth',1,'Color',[1 0 0]);

ax(2).XTick = [0 K/100 K 100*K];
ax(2).XTickLabel = {'$0$','$0.01K$', '$K$', '$100K$'};
ax(2).YTick = [0 1/lysis_max 1/.03];
ax(2).YTickLabel = {'$0$', '$\frac{1}{\eta_{\mathrm{max}}}$', '$\frac{1}{\delta_B}$'};


ax(2).XLabel.String = 'Resources, R';
ax(2).YLabel.String = 'Latent Period, $\frac{1}{\eta}$';

ax(2).YLabel.Units = 'normalized';

text(-0.3,1,'(B)', 'Units', 'normalized')

ax(2) = plotformat(ax(2));
lgd = legend(ax(2));
lgd.String = lgd.String(1:3);
lgd.Location = 'northeast';

hold off

%% 3. Burst size as a function of resources
%f(3) = figure('Position', [100     100   600   400]);
ax(3) = subplot(2,2,3);%axes;
R = logspace(-2,4,51); %Resources in nM
K = 20; % Half-saturation constant for nutrient uptake in nM
lysis_max = 2; % maximum lysis rate per day
mat_max = 400; % Maximial mautration rate when no cost to decoupling in per day

mat_lysis = [0 0;...
         1 0; ...
         .75 .25];

legendlabels = {'$\rho_m = 0.0, \rho_\eta = 0.0$', '$\rho_m = 1.0, \rho_\eta = 0.0$','$1 > \rho_m > \rho_\eta > 0.0$'};

linecolors = [0 0 0; .75 .75 .75; .6 .6 .6];
linestyles = {'-','-', '--'};

for i = 1:size(mat_lysis,1)

    lysis_rate = (1-mat_lysis(i,2))*(lysis_max) + mat_lysis(i,2)*lysis_max.*(R)./(R+K);
    mat_rate = (1-mat_lysis(i,1))*(mat_max) + mat_lysis(i,1)*mat_max.*(R)./(R+K);
    
    burst_size = mat_rate./lysis_rate;
    
    loglog(R, burst_size, LineWidth= 3, Color= linecolors(i,:), LineStyle= linestyles{i},    DisplayName= legendlabels{i})
    hold on;
    
end

ax(3).XTick = [0 K/100 K 100*K];
ax(3).XTickLabel = {'$0$','$0.01K$', '$K$', '$100K$'};
ax(3).YTick = [0 0.01*mat_max/lysis_max mat_max/lysis_max];
ax(3).YTickLabel = {'$0$','$0.01\beta_{\mathrm{max}$', '$\beta_{\mathrm{max}} = \frac{m_{\mathrm{max}}}{\eta_{\mathrm{max}}}$'};

ax(3).XLabel.String = 'Resources, R';
ax(3).YLabel.String = 'Burst size, $\beta$';

ax(3).YLabel.Units = 'normalized';

text(-0.45,1.1,'(C)', 'Units', 'normalized')

ax(3) = plotformat(ax(3));

hold off


%% 4. maximum maturation rate as a function of cost

%f(4) = figure('Position', [100     100   600   400]);
ax(4) = subplot(2,2,4);%axes;
mat_max = 400; % Maximial mautration rate when no cost to decoupling in per day
mat_plasticity = [0, .5, 1]; % degree of maturation rate plasticity.
lambda = 0:.01:1; % cost of trait invariance

for i = 1:length(mat_plasticity)

    mat_max_lambda = mat_max*(1-lambda*(1-mat_plasticity(i)));

    plot(0:.01:1,mat_max_lambda,'LineWidth',3, 'Color',color_mat_plasticity(i,:),'LineStyle','-','DisplayName',sprintf('$\\rho_m = %.1f$',mat_plasticity(i))); hold on;
end

text(-0.35,1.1,'(D)', 'Units', 'normalized')
ax(4).YTick = [0 mat_max];
ax(4).XTick = [0 1];
ax(4).XTickLabel = {'$0$','$1$'};
ax(4).YTickLabel = {'$0$','$m_{\mathrm{max,abs}}$'};
ax(4).XLabel.String = 'Invariance cost, $\lambda$';
ax(4).YLabel.String = 'Max. maturation rate, $m_{\mathrm{max}}$';

ax(4) = plotformat(ax(4));

hold off

