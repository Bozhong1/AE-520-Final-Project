% Track 1 ramjet: runs the analysis and prints the main results
P   = ramjet_params();
res = ramjet_analysis(P);
res.V = ramjet_validation(P, res);

A = res.A;  B = res.B;  C = res.C;  d = res.pts.des;  o = res.pts.opt;
fprintf('Part A: (At/Ac)min = %.4f, M_start = %.3f\n', A.AtAc_min, A.Mstart);
fprintf('Part B: p3 = %.2f kPa, T3 = %.1f K, p03 = %.2f kPa, T03 = %.1f K\n', ...
    B.p3/1e3, B.T3, B.p03/1e3, B.T03);
fprintf('Part C: q_choke = %.3f MJ/kg, q(T04 = %.0f K) = %.3f MJ/kg\n', ...
    C.qchoke/1e6, P.T0max, C.qT/1e6);
fprintf('        M4 = %.4f, p4 = %.2f kPa, T4 = %.1f K, p04 = %.2f kPa\n', ...
    d.M(4), d.p(4)/1e3, d.T(4), d.p0(4)/1e3);
fprintf('Part D: pe = pinf:     Ae/A* = %.3f, Me = %.3f, Te = %.1f K, ue = %.1f m/s\n', ...
    d.AR, d.Me, d.Te, d.ue);
fprintf('        pe = 0.9 pinf: Ae/A* = %.3f, Me = %.3f, Te = %.1f K, ue = %.1f m/s\n', ...
    o.AR, o.Me, o.Te, o.ue);
fprintf('Largest conservation residual = %.1e\n', res.V.cons.max);
