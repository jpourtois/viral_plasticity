% Add all n infected classes for each virus
function y_RSIV = FUN_sumI(y, params)

    RS = y(:,1:2);
    I = y(:,3:(2 + params.m*params.n));
    I_sum = [];

    for i = 1:params.m 

        I_m = sum(I(:,i:params.m:size(I,2)),2);
        I_sum = [I_sum I_m];

    end

    V = y(:,end-params.m + 1:end);

    y_RSIV = [RS,I_sum,V];

end