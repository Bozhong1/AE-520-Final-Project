function P = ramjet_params()
% Given data and numerical settings for the Track 1 ramjet (SI units)
P.gam = 1.4;  P.R = 287;  P.cp = 1004.5;
P.Minf = 3.0;  P.Tinf = 220;  P.pinf = 8.0e3;
P.AtAc = 0.75;
P.Ms = 3.0;         % Mach number ahead of the inlet normal shock
P.M3 = 0.25;
P.qmax = 2.0e6;  P.T0max = 1800;
P.ARmin = 1.5;  P.ARmax = 5.0;
P.ptol = 0.10;      % allowed |pe - pinf|/pinf
P.tolM = 1e-12;     % bisection tolerance on Mach number
P.Nq = 401;  P.NAR = 351;
end
