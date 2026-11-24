%% Author: Julie Pourtois
% Script creates Figure 7: Coexistence between viruses with different plasticity.

%%
%  Model parameters
params = FUN_params_lowS();

params.Sout = 10^6;
params.Rout = 50;
params.omega = 0.5; 
params.phi = 5*10^(-10);
params.deltaS = 0.03;
params.r0 = 100;
params.eta0 = 1.95;

params.lambda = 0.2;
params.m = 2; % Number of viruses

% Simulation parameter
maxT = 1000;

% Figure settings
fntsz = 14;

my_colors = [
    1 1 1; % White - No coexistence
    0.4 0.8 1; % Blue - Coexistence
    0.8 0.8 0.8; % Grey - Self-invasion
    ];


%% Analysis

%%% Example of double invasion 

params.rhoM = [0.2 0.7]; % Other options: [0.4 0.5],[0.1 0.5];
params.rhoEta = [0.2 0.7]; % Other options: [0.4 0.5],[0.1 0.5];

% V1 invades V2
y0 = FUN_makey0(100, 10^8, [10^0; 10^8],params.n,params.m);


[t_out1, y_out1] = myode45(@(t,y) ODE_RSnIV(t,y,params), 0, maxT, y0, 10^(-10), params,[]);

y_out_RSIV1 = FUN_sumI(y_out1, params);

% V2 invades V1
y0 = FUN_makey0(100, 10^8, [10^8; 10^0],params.n,params.m);

[t_out2, y_out2] = myode45(@(t,y) ODE_RSnIV(t,y,params), 0, maxT, y0, 10^(-10), params,[]);

y_out_RSIV2 = FUN_sumI(y_out2, params);

%% Perform double invasion analysis properly (a few minutes)

rhoM_range = 0:0.05:1;
rhoM_increase = zeros([length(rhoM_range) length(rhoM_range)]);

params.rhoM = [0 0]; 
params.rhoEta = [0 0]; 

for i = 1:length(rhoM_range) 

    % Start with virus 1 and let it go to equilibrium
    params.rhoM = [rhoM_range(i) 0]; 
    params.rhoEta = [rhoM_range(i) 0]; 
    y0 = FUN_makey0(100, 10^8, [10^8; 0],params.n,params.m);

    [t_out, y_out_single] = ode45(@(t,y) ODE_RSnIV(t,y,params), 0:0.1:maxT, y0);

    y0 = y_out_single(end,:);
    y0(end) = 1;

    for j = 1:length(rhoM_range)

        % Introduce virus 2 and see if the maximum increases in the second
        % half of the simulation.
        params.rhoM = [rhoM_range(i) rhoM_range(j)];
        params.rhoEta = [rhoM_range(i) rhoM_range(j)];

        [t_out, y_out_invasion] = ode45(@(t,y) ODE_RSnIV(t,y,params), 0:1:1000, y0);
    
        % Did density increase over in the second half of the analysis compared to the first half?
        rhoM_increase(j,i) = max(y_out_invasion(500:1000,end)) - max(y_out_invasion(1:500, end));

    end

end
%%
save('../results/rhoM_increase.mat', 'rhoM_increase') % Save results if wanted

%%
load("../results/rhoM_increase.mat") % Load data if wanted

%%

figure;
subplot(1,3,1)
plot(t_out1,y_out_RSIV1)
hold on
set(gca,'yscale','log')
xlabel({'Time $(d)$'},'Interpreter','latex', 'FontSize',fntsz)
ylabel('Densities $(L^{-1})$','Interpreter','latex','FontSize',fntsz)
title('Invasion of $V_2$ by $V_1$','Interpreter','latex','FontSize',fntsz)
ylim([10^(-5) 10^12])
xlim([0 1000])
lgnd = legend('Resources','Susceptible','Infected 1','Infected 2','Viruses 1 ($\rho_{m_1} = 0.2$, $\rho_{\eta_1} = 0.2$)','Viruses 2 ($\rho_{m_2} = 0.7$, $\rho_{\eta_2} = 0.7$)', ...
    'Location','southoutside','Orientation','horizontal','NumColumns',2,'Interpreter','latex','FontSize',fntsz);
lgnd.Position(1) = 0.20;
lgnd.Position(2) = 0.04;
legend boxoff
text(-0.2, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);

% Move panel up for legend
pos=get(gca,'position');  

pos(4)=0.73*pos(4);
pos(2)=pos(2)+0.18; 
pos(2)
set(gca,'position',pos)

subplot(1,3,2)
plot(t_out2,y_out_RSIV2)
hold on
set(gca,'yscale','log')
xlabel('Time $(d)$','Interpreter','latex','FontSize',fntsz)
ylabel('Densities $(L^{-1})$','Interpreter','latex','FontSize',fntsz)
title('Invasion of $V_1$ by $V_2$','Interpreter','latex','FontSize',fntsz)
ylim([10^(-5) 10^12])
xlim([0 1000])
text(-0.2, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz);

% Move panel up for legend
pos=get(gca,'position');  
pos(4)=0.73*pos(4); % Change height
pos(2)=pos(2) +0.18; % Change starting position
set(gca,'position',pos)

% Plot coexistence heatmap

coexistence = (rhoM_increase > 0) & (rhoM_increase' > 0);
diagMask = logical(eye(size(coexistence)));
coexistence = coexistence*1;
coexistence(diagMask) = 2; % Mask the diagonal for self-invasion

ax(3) = subplot(1,3,3);
imagesc(rhoM_range,rhoM_range, coexistence)
axis xy
axis square
xlabel('Plasticity of virus 1, $\rho_{m_1}$', 'Interpreter','latex', 'FontSize', fntsz)
ylabel('Plasticity of virus 2, $\rho_{m_2}$', 'Interpreter','latex', 'FontSize', fntsz)
colormap(ax(3), my_colors);
clim([0 3])
text(-0.2, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz);
hold on;

p1 = plot(NaN, NaN, 's', 'MarkerFaceColor', my_colors(2,:), 'MarkerEdgeColor', 'none');
p2 = plot(NaN, NaN, 's', 'MarkerFaceColor', my_colors(3,:), 'MarkerEdgeColor', 'none');
legend([p1, p2], {'Coexistence', 'Self'}, 'Location', 'east','FontSize', 12, 'Interpreter','latex');
legend boxoff

hold off;

% Fix panel position
pos=get(gca,'position'); 
pos(4)=1.4*pos(4); % Change height
pos(2)=-0.03; % Change starting position
set(gca,'position',pos)




