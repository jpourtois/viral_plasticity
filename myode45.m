%% This function is a wrapper on top of the ode45 function to ensure that variable values at or below the threshold are set to 0.
% Author: Tapan Goel
% The function takes the odefunction, the initial and final time points,
% initial condition, density threshold and simulation parameters as input.
% options can be passed as an empty struct or and odeset struct with other
% ode options. 

function [T,Y] = myode45(odefun,t0,tf,y0,threshold,params,options)
    
    function [state, isterminal, direction] = ExtinctionThresh(t,y) %extinction threshold terminates integration when any of the state variables fall below the threshold and are decreasing.
        state = y-threshold;
        isterminal = ones(size(y));
        direction = -1*ones(size(y));
    end

    options = odeset(options,'Events', @ExtinctionThresh);

    t_temp = t0;
    y_temp = y0;
    T = [];
    Y = [];
    while t_temp < tf  
        %t_temp
        %tf
        [t,y,t_temp,y_temp,ie] = ode45(odefun,[t_temp tf],y_temp,options); %solve the odes till extinction event happens
        T = [T;t]; % append the time and state vectors till the extinction event.
        Y = [Y;y];
        
        if(size(y_temp,1) ~= 0)
            y_temp(y_temp <= threshold') = 0; % set all statevariables below threshold to be zero before continuing integration.
        end 
    end

end

     
