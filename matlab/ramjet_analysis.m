function res = ramjet_analysis(P)
% Parts A to D, design sweep, and sensitivity cases
g = P.gam;  R = P.R;  cp = P.cp;
f = gasdyn(g);

% freestream
fs.T0 = P.Tinf*f.T0T(P.Minf);
fs.p0 = P.pinf*f.p0p(P.Minf);
fs.a  = sqrt(g*R*P.Tinf);
fs.u  = P.Minf*fs.a;

% Part A: inlet starting
kant = @(M) 1./(f.FA(M).*f.shock_p0(M));
A.Mgrid = linspace(1, 5, 401);
A.kant  = kant(A.Mgrid);
A.isen  = 1./f.FA(A.Mgrid);
A.M2    = f.shock_M2(P.Minf);
A.p0r   = f.shock_p0(P.Minf);
A.F     = f.FA(P.Minf);
A.AtAc_min  = kant(P.Minf);
A.AtAc_isen = 1/A.F;
A.margin    = P.AtAc/A.AtAc_min - 1;
A.Mstart    = bisect(@(M) kant(M) - P.AtAc, 1, 10, P.tolM);
A.ustart    = A.Mstart*fs.a;
A.Mt_started   = bisect(@(M) f.FA(M) - P.AtAc*A.F, 1, P.Minf, P.tolM);
A.p0r_throat   = f.shock_p0(A.Mt_started);
A.Mt_unstarted = bisect(@(M) f.FA(M) - P.AtAc*f.FA(A.M2), 0.01, 1, P.tolM);

% Part B: normal shock and diffuser
B.M2  = f.shock_M2(P.Ms);
B.p0r = f.shock_p0(P.Ms);
B.p02 = fs.p0*B.p0r;
B.T02 = fs.T0;
B.p2  = B.p02/f.p0p(B.M2);
B.T2  = B.T02/f.T0T(B.M2);
B.p03 = B.p02;
B.T03 = B.T02;
B.p3  = B.p03/f.p0p(P.M3);
B.T3  = B.T03/f.T0T(P.M3);
B.A2  = f.FA(P.Ms)/f.FA(P.Minf);
B.A3  = B.A2*f.FA(P.M3)/f.FA(B.M2);
B.ds  = -R*log(B.p0r);

% Part C: combustor limits
C0 = ramjet_combustor(P, B.T03, B.p03, 0);
C.T0star    = C0.T0star;
C.qchoke    = C0.qchoke;
C.qT        = cp*(P.T0max - B.T03);
C.p0r_choke = 1/f.ray_p0(P.M3);
C.p4_choke  = B.p3/f.ray_p(P.M3);
C.T4_choke  = B.T3/f.ray_T(P.M3);
C.M_Tmax    = 1/sqrt(g);
C.T4_max    = B.T3*f.ray_T(C.M_Tmax)/f.ray_T(P.M3);

% design sweep over q and Ae/A*
D.q  = linspace(0, P.qmax, P.Nq);
D.AR = linspace(P.ARmin, P.ARmax, P.NAR);
sw   = sweep_combustor(P, B, D.q);
D.T04 = sw.T04;  D.M4 = sw.M4;  D.p04 = sw.p04;
D.p4  = sw.p4;   D.T4 = sw.T4;  D.choked = sw.choked;
D.Astar_A3 = 1./f.FA(D.M4);
[D.AR_m,  D.Me_m,  D.ue_m]  = nozzle_for_pe(P, D.p04, D.T04, P.pinf);
[D.AR_hi, D.Me_hi, D.ue_hi] = nozzle_for_pe(P, D.p04, D.T04, (1 - P.ptol)*P.pinf);
[D.AR_lo, D.Me_lo, D.ue_lo] = nozzle_for_pe(P, D.p04, D.T04, (1 + P.ptol)*P.pinf);

D.Me = zeros(size(D.AR));
for j = 1:numel(D.AR)
    D.Me(j) = bisect(@(M) f.FA(M) - D.AR(j), 1, 10, P.tolM);
end
D.Te = D.T04(:)*(1./f.T0T(D.Me));
D.pe = D.p04(:)*(1./f.p0p(D.Me));
D.ue = sqrt(g*R*D.Te).*D.Me;
D.min_shock_exit_ratio = min(min(D.pe.*f.shock_p(D.Me)))/P.pinf;

ok_q = ~D.choked(:) & (D.T04(:) <= P.T0max);
ok_p = abs(D.pe/P.pinf - 1) <= P.ptol;
D.feasible = ok_p & ok_q;
ue_f = D.ue;
ue_f(~D.feasible) = -Inf;
[D.ue_grid, k] = max(ue_f(:));
[i, j] = ind2sub(size(ue_f), k);
D.q_grid  = D.q(i);
D.AR_grid = D.AR(j);

% heat addition from zero to thermal choking
L.q = linspace(0, C.qchoke, 361);
L.q(end) = C.qchoke*(1 - 1e-12);
lw = sweep_combustor(P, B, L.q);
L.T04 = lw.T04;  L.M4 = lw.M4;  L.p04 = lw.p04;  L.p4 = lw.p4;  L.T4 = lw.T4;
[L.AR_m,  ~, L.ue_m]  = nozzle_for_pe(P, L.p04, L.T04, P.pinf);
[L.AR_hi, ~, L.ue_hi] = nozzle_for_pe(P, L.p04, L.T04, (1 - P.ptol)*P.pinf);
[L.AR_lo, ~, L.ue_lo] = nozzle_for_pe(P, L.p04, L.T04, (1 + P.ptol)*P.pinf);

% operating points at the temperature limit
pts.noheat = ramjet_flowpath(P, 0, []);
pts.des    = ramjet_flowpath(P, C.qT, []);
p04 = pts.des.p0(4);
pts.opt    = ramjet_flowpath(P, C.qT, f.FA(f.Mofp(p04/((1 - P.ptol)*P.pinf))));
pts.und    = ramjet_flowpath(P, C.qT, f.FA(f.Mofp(p04/((1 + P.ptol)*P.pinf))));
pts.ARmin  = ramjet_flowpath(P, C.qT, P.ARmin);
pts.ARmax  = ramjet_flowpath(P, C.qT, P.ARmax);
pts.q_even = bisect(@(q) matched_ue(P, B, q) - fs.u, 0, C.qT, 1e-3);
Pt = P;
Pt.Ms = A.Mt_started;
pts.thr = ramjet_flowpath(Pt, C.qT, []);

% nozzle trade at the temperature limit
N.AR  = D.AR;
N.Me  = D.Me;
N.Te  = pts.des.T0(4)./f.T0T(N.Me);
N.pe  = pts.des.p0(4)./f.p0p(N.Me);
N.ue  = N.Me.*sqrt(g*R*N.Te);
N.ceq = N.ue + (N.pe - P.pinf).*R.*N.Te./(N.pe.*N.ue);

% sensitivity 1: inlet stagnation-pressure recovery p03/p0inf
S1.pid = linspace(0.25, 1, 151);
S1.rb  = pts.des.p0(4)/pts.des.p0(3);
[S1.AR, S1.Me, S1.ue] = nozzle_for_pe(P, S1.pid*fs.p0*S1.rb, ...
    pts.des.T0(4)*ones(size(S1.pid)), P.pinf);

% thermally perfect air between T03 and the temperature limit
[h3, T.cp3, T.gam3] = air_tpg(B.T03, R);
[h4, T.cp4, T.gam4] = air_tpg(P.T0max, R);
T.dh    = h4 - h3;
T.ratio = T.dh/C.qT;
T.T04   = bisect(@(x) air_tpg(x, R) - h3 - C.qT, B.T03, P.T0max, 1e-9);

% sensitivity 2: nozzle with the ratio of specific heats of air at T04
S2.gam = T.gam4;
f2     = gasdyn(S2.gam);
S2.cp  = S2.gam*R/(S2.gam - 1);
S2.Me  = f2.Mofp(pts.des.p0(4)/P.pinf);
S2.AR  = f2.FA(S2.Me);
S2.Te  = pts.des.T0(4)/f2.T0T(S2.Me);
S2.ue  = S2.Me*sqrt(S2.gam*R*S2.Te);

res.P = P;  res.fs = fs;  res.A = A;  res.B = B;  res.C = C;  res.D = D;
res.L = L;  res.pts = pts;  res.N = N;  res.S1 = S1;  res.S2 = S2;  res.T = T;
end

function sw = sweep_combustor(P, B, q)
n = numel(q);
sw.T04 = zeros(1, n);  sw.M4 = zeros(1, n);  sw.p04 = zeros(1, n);
sw.p4  = zeros(1, n);  sw.T4 = zeros(1, n);  sw.choked = false(1, n);
for i = 1:n
    C = ramjet_combustor(P, B.T03, B.p03, q(i));
    sw.T04(i) = C.T04;  sw.M4(i) = C.M4;  sw.p04(i) = C.p04;
    sw.p4(i)  = C.p4;   sw.T4(i) = C.T4;  sw.choked(i) = C.choked;
end
end

function [AR, Me, ue] = nozzle_for_pe(P, p04, T04, pe)
% nozzle that expands isentropically from (p04, T04) to pe
f  = gasdyn(P.gam);
Me = f.Mofp(p04/pe);
AR = f.FA(Me);
ue = Me.*sqrt(P.gam*P.R*T04./f.T0T(Me));
end

function ue = matched_ue(P, B, q)
C = ramjet_combustor(P, B.T03, B.p03, q);
[~, ~, ue] = nozzle_for_pe(P, C.p04, C.T04, P.pinf);
end
