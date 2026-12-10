function f = gasdyn(g)
% Calorically perfect gas relations as functions of Mach number

% isentropic
f.T0T  = @(M) 1 + (g-1)/2*M.^2;
f.p0p  = @(M) (1 + (g-1)/2*M.^2).^(g/(g-1));
f.FA   = @(M) (1./M).*((2/(g+1))*(1 + (g-1)/2*M.^2)).^((g+1)/(2*(g-1)));
f.Mofp = @(p0p) sqrt(2/(g-1)*(p0p.^((g-1)/g) - 1));

% normal shock, M = upstream Mach number
f.shock_r  = @(M) (g+1)*M.^2./(2 + (g-1)*M.^2);
f.shock_p  = @(M) 1 + 2*g/(g+1)*(M.^2 - 1);
f.shock_M2 = @(M) sqrt((1 + (g-1)/2*M.^2)./(g*M.^2 - (g-1)/2));
f.shock_p0 = @(M) f.shock_r(M).^(g/(g-1)).*f.shock_p(M).^(-1/(g-1));

% Rayleigh flow, ratios to the sonic state
f.tau    = @(M) 2*(g+1)*M.^2.*(1 + (g-1)/2*M.^2)./(1 + g*M.^2).^2;
f.ray_p  = @(M) (g+1)./(1 + g*M.^2);
f.ray_T  = @(M) M.^2.*f.ray_p(M).^2;
f.ray_p0 = @(M) f.ray_p(M).*((2 + (g-1)*M.^2)/(g+1)).^(g/(g-1));
f.ray_M  = @(y) sqrt((1 - sqrt(1-y))./(1 + g*sqrt(1-y)));   % subsonic M for y = T0/T0*
end
