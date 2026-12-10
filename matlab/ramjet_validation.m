function V = ramjet_validation(P, res)
% Checks against tables and known results, conservation residuals, convergence
g = P.gam;  R = P.R;  cp = P.cp;
f = gasdyn(g);
B = res.B;  C = res.C;  D = res.D;  pts = res.pts;

% tabulated values for gamma = 1.4 (course gas tables; Rayleigh: Anderson Table A.3)
V.calc = [f.shock_M2(3), f.shock_p(3), f.shock_p(3)/f.shock_r(3), f.shock_p0(3), ...
    f.FA(3), 1/f.T0T(3), f.FA(0.25), 1/f.p0p(0.25), ...
    f.tau(0.24), f.ray_p0(0.24), f.tau(0.54), f.ray_p0(0.54), f.ray_p(0.54)];
V.ref  = [0.4752, 10.3333, 2.6790, 0.3283, 4.2346, 0.3571, 2.4027, 0.9575, ...
    0.2395, 1.221, 0.7470, 1.098, 1.704];

% starting example of the course notes: Ac/At = 1.5
kant = @(M) 1./(f.FA(M).*f.shock_p0(M));
V.Mstart_notes = bisect(@(M) kant(M) - 1/1.5, 1, 10, P.tolM);

% bisection against the closed-form Rayleigh root and against fzero
ok = ~D.choked;
V.closed_maxdiff = max(abs(D.M4(ok) - f.ray_M(D.T04(ok)/C.T0star)));
Mf = fzero(@(M) f.FA(M) - pts.des.AR, [1 10], optimset('TolX', 1e-15));
V.fzero_diff = abs(Mf - pts.des.Me);

% bisection history for M4 at the temperature limit
Cd = ramjet_combustor(P, B.T03, B.p03, C.qT);
M4_exact    = f.ray_M(P.T0max/C.T0star);
V.M4_exact  = M4_exact;
V.bis_iter  = (1:numel(Cd.hist)).';
V.bis_err   = abs(Cd.hist - M4_exact);
V.bis_bound = (1 - P.M3)./2.^V.bis_iter;

% RK4 integration of the differential conservation laws
V.rk_N = 2.^(1:9);
for n = 1:numel(V.rk_N)
    [Mn, pn] = rayleigh_march(P, P.M3, B.p3, B.T3, B.T03, P.T0max, V.rk_N(n));
    V.rk_errM(n) = abs(Mn - M4_exact);
    V.rk_errp(n) = abs(pn/Cd.p4 - 1);
    V.rk_mom(n)  = abs(pn*(1 + g*Mn^2)/(B.p3*(1 + g*P.M3^2)) - 1);
end
V.rk_order = log2(V.rk_errM(1:end-1)./V.rk_errM(2:end));

% refinement of the design-sweep grid
V.gr_level = 0:6;
for n = 1:numel(V.gr_level)
    Nq  = 20*2^V.gr_level(n) + 1;
    NAR = 14*2^V.gr_level(n) + 1;
    V.gr_dq(n)  = P.qmax/(Nq - 1);
    V.gr_dAR(n) = (P.ARmax - P.ARmin)/(NAR - 1);
    V.gr_ue(n)  = grid_optimum(P, B, Nq, NAR);
end
V.gr_err = pts.opt.ue - V.gr_ue;

% conservation residuals at the recommended design
s = pts.des;
flux = @(p, T, M) p./(R*T).*M.*sqrt(g*R*T);
imp  = @(p, M) p.*(1 + g*M.^2);
h0   = @(T, M) cp*T.*f.T0T(M);
c.shock_mass = flux(s.p(2), s.T(2), s.M(2))/flux(s.pre.p, s.pre.T, s.pre.M) - 1;
c.shock_mom  = imp(s.p(2), s.M(2))/imp(s.pre.p, s.pre.M) - 1;
c.shock_en   = h0(s.T(2), s.M(2))/h0(s.pre.T, s.pre.M) - 1;
c.comb_mass  = flux(s.p4_rayleigh, s.T4_rayleigh, s.M(4))/flux(s.p(3), s.T(3), s.M(3)) - 1;
c.comb_mom   = imp(s.p4_rayleigh, s.M(4))/imp(s.p(3), s.M(3)) - 1;
c.comb_en    = h0(s.T4_rayleigh, s.M(4))/(h0(s.T(3), s.M(3)) + s.q) - 1;
mdot = s.rho.*s.u.*s.A;
c.mdot_max = max(abs(mdot/mdot(1) - 1));
c.energy   = (cp*s.T(6) + s.ue^2/2)/(cp*res.fs.T0 + s.q) - 1;
c.ds_diff  = (s.ds(3) - s.ds(2))/R;
c.ds_noz   = (s.ds(6) - s.ds(4))/R;
c.max = max(abs([c.shock_mass, c.shock_mom, c.shock_en, c.comb_mass, c.comb_mom, ...
    c.comb_en, c.mdot_max, c.energy, c.ds_diff, c.ds_noz]));
V.cons = c;

% limiting cases q = 0 and q -> q_choke
n0 = pts.noheat;
V.lim_q0 = max(abs([n0.M(4) - P.M3, n0.p0(4)/B.p03 - 1, n0.T0(4)/B.T03 - 1]));
Cq = ramjet_combustor(P, B.T03, B.p03, C.qchoke*(1 - 1e-12));
V.lim_choke_M4 = Cq.M4;
end

function ue_best = grid_optimum(P, B, Nq, NAR)
% largest feasible exit velocity on an Nq-by-NAR grid
f  = gasdyn(P.gam);
q  = linspace(0, P.qmax, Nq);
AR = linspace(P.ARmin, P.ARmax, NAR);
ue_best = -Inf;
Me = zeros(1, NAR);
for j = 1:NAR
    Me(j) = bisect(@(M) f.FA(M) - AR(j), 1, 10, P.tolM);
end
for i = 1:Nq
    C = ramjet_combustor(P, B.T03, B.p03, q(i));
    if C.choked || C.T04 > P.T0max
        continue
    end
    pe = C.p04./f.p0p(Me);
    ue = Me.*sqrt(P.gam*P.R*C.T04./f.T0T(Me));
    ok = abs(pe/P.pinf - 1) <= P.ptol;
    ue_best = max([ue_best, ue(ok)]);
end
end
