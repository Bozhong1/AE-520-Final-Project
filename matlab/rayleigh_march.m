function [M4, p4, T4] = rayleigh_march(P, M3, p3, T3, T03, T04, N)
% RK4 integration of d(M^2)/dT0 and dp/dT0 for constant-area heating, N steps
g = P.gam;
h = (T04 - T03)/N;
y = [M3^2; p3];
T0 = T03;
for k = 1:N
    k1 = rhs(T0,       y,          g);
    k2 = rhs(T0 + h/2, y + h/2*k1, g);
    k3 = rhs(T0 + h/2, y + h/2*k2, g);
    k4 = rhs(T0 + h,   y + h*k3,   g);
    y  = y + h/6*(k1 + 2*k2 + 2*k3 + k4);
    T0 = T0 + h;
end
M4 = sqrt(y(1));
p4 = y(2);
T4 = T3*(p4*M4/(p3*M3))^2;
end

function dy = rhs(T0, y, g)
m2 = y(1);
c  = (1 + (g-1)/2*m2)/((1 - m2)*T0);
dy = [m2*(1 + g*m2)*c; -y(2)*g*m2*c];
end
