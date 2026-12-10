function S = ramjet_flowpath(P, q, AR)
% Station states for heat addition q [J/kg] and nozzle area ratio AR = Ae/A*.
% AR = [] gives the nozzle that expands to pe = pinf.
% Columns: 1 freestream, 2 behind the shock, 3 combustor entrance,
%          4 combustor exit, 5 nozzle throat, 6 nozzle exit.  Areas are A/Ac.
g = P.gam;  R = P.R;  cp = P.cp;
f = gasdyn(g);

T0inf = P.Tinf*f.T0T(P.Minf);
p0inf = P.pinf*f.p0p(P.Minf);

% normal shock at Ms, then isentropic diffuser to M3
M2  = f.shock_M2(P.Ms);
p02 = p0inf*f.shock_p0(P.Ms);
A2  = f.FA(P.Ms)/f.FA(P.Minf);
T03 = T0inf;
p03 = p02;
A3  = A2*f.FA(P.M3)/f.FA(M2);

C = ramjet_combustor(P, T03, p03, q);

% nozzle: choked throat, supersonic exit
Mt = 1;  Me = NaN;  Astar = NaN;
if C.choked
    Mt = NaN;  AR = NaN;
else
    Astar = A3/f.FA(C.M4);
    if isempty(AR)
        Me = f.Mofp(C.p04/P.pinf);
        AR = f.FA(Me);
    else
        Me = bisect(@(M) f.FA(M) - AR, 1, 10, P.tolM);
    end
end

S.name = {'inf', '2', '3', '4', 't', 'e'};
S.q = q;  S.AR = AR;  S.choked = C.choked;
S.T0star = C.T0star;  S.qchoke = C.qchoke;
S.M   = [P.Minf, M2, P.M3, C.M4, Mt, Me];
S.T0  = [T0inf, T0inf, T03, C.T04, C.T04, C.T04];
S.p0  = [p0inf, p02, p03, C.p04, C.p04, C.p04];
S.A   = [1, A2, A3, A3, Astar, AR*Astar];
S.T   = S.T0./f.T0T(S.M);
S.p   = S.p0./f.p0p(S.M);
S.rho = S.p./(R*S.T);
S.a   = sqrt(g*R*S.T);
S.u   = S.M.*S.a;
S.ds  = cp*log(S.T/P.Tinf) - R*log(S.p/P.pinf);

% state just ahead of the shock, and station 4 from the Rayleigh ratios
S.pre.M = P.Ms;
S.pre.p = p0inf/f.p0p(P.Ms);
S.pre.T = T0inf/f.T0T(P.Ms);
S.T4_rayleigh = C.T4;
S.p4_rayleigh = C.p4;

S.Me = Me;  S.pe = S.p(6);  S.Te = S.T(6);  S.ue = S.u(6);  S.uinf = S.u(1);
S.ceq = S.ue + (S.pe - P.pinf)/(S.rho(6)*S.ue);
S.Fsp = S.ceq - S.uinf;
end
