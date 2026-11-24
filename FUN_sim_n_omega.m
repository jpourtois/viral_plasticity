% Run simulations over periods with different mixing rates.

function [y_out, t_out] = FUN_sim_n_omega(t_vec, omega_vec, y0, params)

    t_out = 0;
    y_out = y0';

    %thresh = zeros(length(y0),1) + 10^(-5);
    params.thresh(1) = 10^(-30);
    
    for n = 1:length(t_vec)
      
        maxT = t_vec(n);
        params.omega = omega_vec(n);
        
        if (params.thresh == 0)
            [t,y] = ode45(@(t,y) ODE_RSnIV(t,y,params), 0:params.time_step:maxT, y0);

        else 
            [t,y] = myode45(@(t,y) ODE_RSnIV(t,y,params),0,maxT,y0, params.thresh,params,[]);
        end
        
        y_out = [y_out; y(1:(end),:)];
        t_out = [t_out; t(1:(end)) + t_out(end)];
    
        y0 = y(end,:);
        y0(y0 < 10^(-4)) = 0;
        y0(1) = y(end,1);
    
    end


end