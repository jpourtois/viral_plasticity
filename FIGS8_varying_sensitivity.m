%% Author: Julie Pourtois
% Figure S8

%% How does length of good periods affect fitness of plastic vs aplastic virus?

params = FUN_params_lowS();

params.phi = 5*10^(-11);
params.eta0 = 4;
params.r0 = 100;
params.deltaS = 0.03;

params.m = 2;
params.rhoM = [0 1];
params.rhoEta = [0 1];

y0 = FUN_makey0(100, 5*10^8, [10^9; 10^9],params.n,params.m);

omega_vec = [0 0.1];
omega_vec = repmat(omega_vec, 1, 20);

t_high_range = 50:10:200;
V1_out_thigh = zeros([1 length(t_high_range)]);
V2_out_thigh = zeros([1 length(t_high_range)]);

for i = 1:length(t_high_range)

    t_high = t_high_range(i);
    % Short intervals
    t_vec = [50 t_high];
    t_vec = repmat(t_vec, 1, 20);

    [y_out, t_out] = FUN_sim_n_omega(t_vec, omega_vec, y0, params);

    y_out_RSIV = FUN_sumI(y_out, params);
    V1_out_thigh(i) = y_out_RSIV(end, end-1); 
    V2_out_thigh(i) = y_out_RSIV(end, end); 

end

%How low does deltaS have to be?

params = FUN_params_lowS();

params.phi = 5*10^(-11);
params.eta0 = 4;
params.r0 = 100;
params.deltaS = 0.03;

params.m = 2;
params.rhoM = [0 1];
params.rhoEta = [0 1];

y0 = FUN_makey0(100, 5*10^8, [10^9; 10^9],params.n,params.m);

omega_vec = [0 0.1];
omega_vec = repmat(omega_vec, 1, 20);

t_vec = [50 80];
t_vec = repmat(t_vec, 1, 20);

deltaS_range = 3*10.^(-2:0.1:-1);
V1_out_deltaS = zeros([1 length(deltaS_range)]);
V2_out_deltaS = zeros([1 length(deltaS_range)]);

for i = 1:length(deltaS_range)

    params.deltaS = deltaS_range(i);

    [y_out, t_out] = FUN_sim_n_omega(t_vec, omega_vec, y0, params);

    y_out_RSIV = FUN_sumI(y_out, params);
    V1_out_deltaS(i) = y_out_RSIV(end, end-1); 
    V2_out_deltaS(i) = y_out_RSIV(end, end); 

end
%%
figure;
subplot(1,2,1)
plot(t_high_range,V1_out_thigh, 'Color','#082A5B','LineWidth',1.5)
hold on
plot(t_high_range,V2_out_thigh,'Color','#27C0FE','LineWidth',1.5)
scatter(80,0,50,'r','*')
xlabel('Duration of high-mixing periods $(d)$', 'Interpreter','latex','FontSize',12)
ylabel('Viral density after 20 cycles $(L^{-1})$', 'Interpreter','latex','FontSize',12)
legend('Invariant virus','Plastic virus','Location','southwest')
legend boxoff
text(0.05, 0.9, '$\delta_S = 0.03$ $d^{-1}$', 'Units', 'normalized','FontSize',12, 'Interpreter','latex');
text(-0.2, 1.05, '(A)', 'Units', 'normalized','FontSize',10);
hold off

subplot(1,2,2)
plot(deltaS_range,V1_out_deltaS +1, 'Color','#082A5B','LineWidth',1.5)
hold on
plot(deltaS_range,V2_out_deltaS +1, 'Color','#27C0FE','LineWidth',1.5)
xlabel('Susceptible cell death rate, $\delta_S$ $(d^{-1})$', 'Interpreter','latex','FontSize',12)
xticks([0.03 0.1 0.3])
ylabel('Viral density after 20 cycles $(L^{-1})$', 'Interpreter','latex','FontSize',12)
legend('Invariant virus','Plastic virus')
legend box off
set(gca,'yscale','log')
set(gca,'xscale','log')
text(-0.2, 1.05, '(B)', 'Units', 'normalized','FontSize',10);
hold off