function C = ramjet_combustor(P, T03, p03, q)
% Rayleigh combustor: exit state for heat addition q [J/kg]
g = P.gam;  cp = P.cp;  M3 = P.M3;
f = gasdyn(g);

T3 = T03/f.T0T(M3);
p3 = p03/f.p0p(M3);

C.T0star = T03/f.tau(M3);
C.qchoke = cp*(C.T0star - T03);
C.T04    = T03 + q/cp;
C.choked = C.T04 > C.T0star;
C.M4 = NaN;  C.p4 = NaN;  C.T4 = NaN;  C.p04 = NaN;  C.hist = [];
if C.choked
    return
end

[C.M4, C.hist] = bisect(@(M) f.tau(M) - C.T04/C.T0star, M3, 1, P.tolM);
C.p4  = p3*(1 + g*M3^2)/(1 + g*C.M4^2);
C.T4  = T3*(C.M4/M3)^2*(C.p4/p3)^2;
C.p04 = p03*f.ray_p0(C.M4)/f.ray_p0(M3);
end
