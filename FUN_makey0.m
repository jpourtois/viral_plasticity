% Make initial condition vector.

function y0 = FUN_makey0(R,S,V,n,m)

I = zeros([m*n 1]);

y0 = [R; S; I; V];

end
