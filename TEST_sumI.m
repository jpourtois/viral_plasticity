%% For n = 1 and m= 1, sumI should return y

params.n = 1;
params.m = 1;

y = [0.5 6 5 7; 0.2 6 5 8];

isequal(sumI(y,params),y)

%% For n = 1, m = 2, sumI should return y

params.n = 1;
params.m = 2;

y = [0.5 6 5 5.5 7 8; 0.2 6 5 5.2 8 9];

isequal(sumI(y,params),y)

%% For n = 2, m = 1, sumI should sum only infected classes

params.n = 2;
params.m = 1;

y = [0.5 6 5 5.5 7; 0.2 6 5 5.2 8];

isequal(sumI(y,params),[0.5 6 10.5 7; 0.2 6 10.2 8])

%% For n = 2, m = 3, sumI should sum infected classes for each virus

params.n = 2;
params.m = 3;

y = [0.5, 6, 5, 5.5, 6, 6.5, 7, 7.5, 7, 8, 9; 
     0.2, 6, 5, 5.2, 6, 6.2, 7, 7.2, 8, 9, 10];

isequal(sumI(y,params),[0.5 6 11.5 12.5 13.5 7 8 9; 0.2 6 11.2 12.2 13.2 8 9 10])