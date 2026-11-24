params.omega = 2; % per day, up to 2.5
params.Rout = 0.6;%0.1; %umol per L 0.5
params.Sout = 10^8; % cells per L
params.mu = 1; % per day (higher for bacteria, lower for bigger cells)
params.K = 0.06; %umol per L, usually a bit more than an order of magnitude smaller than Rout
params.epsilon = 6.4*10^(-11); %umol per cell
params.deltaS = 0.06; % per day

eqs = FUN_EQ_RS(params);

dt = FUN_ODE_RS(1,eqs,params);

y0 = [0.1 10^6];
maxT = 1000;

[t,y] = ode45(@(t,y) FUN_ODE_RS(t,y,params), [0 maxT], y0);
eqs_exp = y(end,:);

reps = 5;

eqs_analytic = zeros(reps,2);
eqs_exp = zeros(reps,2);
diff_eqs = zeros(reps, 2);

for i = 1:reps

    params.omega = 10^normrnd(0,0.5); % per day, up to 2.5
    params.Rout = 10^normrnd(-1,1);%0.1; %umol per L 0.5
    params.Sout = 10^normrnd(7,1); % cells per L
    params.mu = normrnd(1,0.1); % per day (higher for bacteria, lower for bigger cells)
    params.K = 10^normrnd(-2,1); %umol per L, usually a bit more than an order of magnitude smaller than Rout
    params.epsilon = 10^normrnd(-11,1); %umol per cell
    params.deltaS = 10^normrnd(-2,0.5); % per day

    eqs_analytic(i,:) = FUN_EQ_RS(params)';

    [t,y] = ode45(@(t,y) FUN_ODE_RS(t,y,params), [0 maxT], y0);
    eqs_exp(i,:) = y(end,:);
    
end

diff_eqs = (eqs_analytic - eqs_exp)./eqs_exp;