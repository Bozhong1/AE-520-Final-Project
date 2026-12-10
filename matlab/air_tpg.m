function [h, cp, gam] = air_tpg(T, R)
% Thermally perfect air: N2 and O2 with harmonic-oscillator vibration
x  = [0.79 0.21];
th = [3390 2270];       % h*nu/k for N2 and O2, K
h  = 3.5*R*T;
cp = 3.5*R + 0*T;
for i = 1:2
    z  = th(i)./T;
    h  = h  + x(i)*R*th(i)./(exp(z) - 1);
    cp = cp + x(i)*R*z.^2.*exp(z)./(exp(z) - 1).^2;
end
gam = cp./(cp - R);
end
