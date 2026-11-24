function param_eq = FUN_param_eq(param_name, param_range,y0,params)

param_eq = zeros([length(param_range), length(y0)]);

for i = 1:length(param_range)

    params.(param_name) = param_range(i);
    [t,y] = myode45(@(t,y) ODE_RSnIV(t,y,params),0,params.maxT,y0,params.low_thresh,params,[]);
   
    param_eq(i,:) = mean(y(t > 400,:),1);

end


end