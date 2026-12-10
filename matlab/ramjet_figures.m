function ramjet_figures(P, res, figdir)
%RAMJET_FIGURES  Draws and exports every figure of the Track 1 report.
%   RAMJET_FIGURES(P, res, figdir) writes vector PDF files to figdir.  Each
%   figure is created at its printed size, so the 9-point labels keep that
%   size in the report.

c.ink  = [0.10 0.10 0.10];          % primary lines and text
c.gray = [0.45 0.45 0.45];          % reference lines
c.lite = [0.93 0.93 0.93];          % region above the temperature limit
c.mid  = [0.80 0.80 0.80];          % region without a steady solution
c.blue = [37 125 224]/255;          % second series
c.org  = [244 114 48]/255;          % third series and highlights

fig_schematic(P, res, figdir, c);
fig_starting(P, res, figdir, c);
fig_heat(P, res, figdir, c);
fig_map(P, res, figdir, c);
fig_stations(P, res, figdir, c);
fig_nozzle(P, res, figdir, c);
fig_validation(res, figdir, c);
end

% ==========================================================================
function fig_schematic(P, res, figdir, c)
%FIG_SCHEMATIC  Flow path drawn with radius proportional to sqrt(area).
des = res.pts.des;
A   = res.A;
x   = [0, 1.4, 2.4, 4.1, 6.5, 7.5, 9.3];   % capture, inlet throat, shock,
                                           % 3, 4, nozzle throat, exit
a   = [1, P.AtAc, des.A(2), des.A(3), des.A(4), des.A(5), des.A(6)];
r   = sqrt(a);
rmax = max(r);

fig = newfig(6.5, 3.05);
ax  = axes(fig, 'Position', [0.005 0.005 0.99 0.99]);
hold(ax, 'on');
axis(ax, 'equal');
axis(ax, 'off');

% combustor region and duct walls
patch(ax, [x(4) x(5) x(5) x(4)], [-r(4) -r(5) r(5) r(4)], [1.00 0.92 0.86], ...
    'EdgeColor', 'none');
plot(ax, x,  r, '-', 'Color', c.ink, 'LineWidth', 1.8);
plot(ax, x, -r, '-', 'Color', c.ink, 'LineWidth', 1.8);
plot(ax, [-1.9, x(end) + 1.7], [0 0], '-.', 'Color', c.gray, 'LineWidth', 0.5);

% station lines and the normal shock
for k = [1 2 4 5 6 7]
    plot(ax, [x(k) x(k)], [-r(k) r(k)], ':', 'Color', c.gray, 'LineWidth', 0.7);
end
plot(ax, [x(3) x(3)], [-r(3) r(3)], '-', 'Color', c.org, 'LineWidth', 1.8);

% flow arrows
arrow(ax, [-1.75 0.30], [-0.45 0.30], c.ink);
arrow(ax, [-1.75 -0.30], [-0.45 -0.30], c.ink);
arrow(ax, [x(end) + 0.35, 0.30], [x(end) + 1.65, 0.30], c.ink);
arrow(ax, [x(end) + 0.35, -0.30], [x(end) + 1.65, -0.30], c.ink);
text(ax, -1.10, 0.62, '{\itM}_\infty, {\itp}_\infty, {\itT}_\infty', ...
    'HorizontalAlignment', 'center');
text(ax, x(end) + 1.00, 0.62, '{\itu}_e, {\itp}_e', 'HorizontalAlignment', 'center');

% heat-addition arrows into the combustor
for xq = linspace(x(4) + 0.45, x(5) - 0.45, 4)
    arrow(ax, [xq, r(4) + 0.55], [xq, r(4) + 0.05], c.org);
    arrow(ax, [xq, -r(4) - 0.55], [xq, -r(4) - 0.05], c.org);
end

% component names inside the duct
text(ax, 0.70, 0.38, 'Inlet', 'HorizontalAlignment', 'center');
text(ax, 0.5*(x(3) + x(4)), 0.38, 'Diffuser', 'HorizontalAlignment', 'center');
text(ax, 0.5*(x(4) + x(5)), 0.38, 'Combustor', 'HorizontalAlignment', 'center');
text(ax, 0.5*(x(4) + x(5)), -0.38, 'heat addition {\itq}', ...
    'HorizontalAlignment', 'center');
text(ax, 0.5*(x(6) + x(7)), 0.38, 'Nozzle', 'HorizontalAlignment', 'center');
text(ax, x(3) + 0.08, -0.62, 'Normal', 'HorizontalAlignment', 'left', 'Color', c.org);
text(ax, x(3) + 0.08, -0.86, 'shock', 'HorizontalAlignment', 'left', 'Color', c.org);

% rows of labels: station, area symbol, Mach number, area ratio
ys = rmax + 1.05;                       % station row (above the duct)
ya = rmax + 0.75;                       % area symbols (above the duct)
ym = -rmax - 0.85;                      % Mach-number row (below the duct)
yr = -rmax - 1.20;                      % area-ratio row (below the duct)
xl = -1.9;
text(ax, xl, ys, 'Station', 'HorizontalAlignment', 'left');
text(ax, xl, ya, 'Area', 'HorizontalAlignment', 'left');
text(ax, xl, ym, 'Mach number', 'HorizontalAlignment', 'left');
text(ax, xl, yr, 'Area / {\itA}_c', 'HorizontalAlignment', 'left');

st  = {'\infty', '', '2', '3', '4', '*', '{\ite}'};
ar  = {'{\itA}_c', '{\itA}_t', '', '{\itA}_3', '{\itA}_4', '{\itA}^*', '{\itA}_e'};
Mv  = {sprintf('%.2f', P.Minf), sprintf('%.2f', A.Mt_started), ...
       sprintf('%.2f | %.3f', P.Ms, des.M(2)), sprintf('%.3f', des.M(3)), ...
       sprintf('%.3f', des.M(4)), '1.00', sprintf('%.2f', des.M(6))};
Av  = {'1.00', sprintf('%.2f', P.AtAc), sprintf('%.2f', des.A(2)), ...
       sprintf('%.2f', des.A(3)), sprintf('%.2f', des.A(4)), ...
       sprintf('%.2f', des.A(5)), sprintf('%.2f', des.A(6))};
for k = 1:7
    text(ax, x(k), ys, st{k}, 'HorizontalAlignment', 'center');
    text(ax, x(k), ya, ar{k}, 'HorizontalAlignment', 'center');
    text(ax, x(k), ym, Mv{k}, 'HorizontalAlignment', 'center');
    text(ax, x(k), yr, Av{k}, 'HorizontalAlignment', 'center');
end
xlim(ax, [-2.0, x(end) + 1.8]);
ylim(ax, [yr - 0.25, ys + 0.25]);
export_pdf(fig, figdir, 'fig_schematic');
end

% ==========================================================================
function fig_starting(P, res, figdir, c)
%FIG_STARTING  Starting limits of the inlet contraction (Part A).
A   = res.A;
fig = newfig(3.6, 2.6);
ax  = axes(fig);
hold(ax, 'on');
h1 = plot(ax, A.Mgrid, A.kant, '-', 'Color', c.ink);
h2 = plot(ax, A.Mgrid, A.isen, '--', 'Color', c.blue);
h3 = plot(ax, [1 5], [P.AtAc P.AtAc], ':', 'Color', c.gray, 'LineWidth', 1.0);
plot(ax, A.Mstart, P.AtAc, 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', c.org, ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.6);
plot(ax, P.Minf, A.AtAc_min, 's', 'MarkerSize', 5.5, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
plot(ax, P.Minf, P.AtAc, 'd', 'MarkerSize', 5.5, 'MarkerFaceColor', c.ink, ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.6);
text(ax, A.Mstart, P.AtAc + 0.045, {'Start,', sprintf('{\\itM}_\\infty = %.2f', A.Mstart)}, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
text(ax, P.Minf + 0.10, P.AtAc + 0.06, 'Design', 'FontSize', 8);
text(ax, P.Minf + 0.08, 0.615, sprintf('Minimum, %.3f', A.AtAc_min), 'FontSize', 8);
text(ax, 4.15, 0.93, 'Self-starting', 'HorizontalAlignment', 'center', 'FontSize', 8);
text(ax, 3.75, 0.42, {'Started flow possible,', 'not self-starting'}, ...
    'HorizontalAlignment', 'center', 'FontSize', 8);
xlabel(ax, 'Flight Mach number');
ylabel(ax, 'Throat-to-capture area ratio');
xlim(ax, [1 5]);
ylim(ax, [0 1.05]);
legend(ax, [h1 h2 h3], {'Kantrowitz limit', 'Isentropic limit', ...
    sprintf('Inlet contraction, %.2f', P.AtAc)}, 'Location', 'southwest', ...
    'Box', 'off', 'FontSize', 8);
export_pdf(fig, figdir, 'fig_starting');
end

% ==========================================================================
function fig_heat(P, res, figdir, c)
%FIG_HEAT  Effect of heat addition on T0, p0, M, and exit velocity.
L  = res.L;  C = res.C;  fs = res.fs;
q  = L.q/1e6;
qT = C.qT/1e6;
qc = C.qchoke/1e6;
qm = P.qmax/1e6;

fig = newfig(6.5, 4.0);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% a) temperatures
ax = nexttile(tl);
hold(ax, 'on');
shade(ax, qT, qc, qm, [0 2800], c);
h1 = plot(ax, q, L.T04, '-', 'Color', c.ink);
h2 = plot(ax, q, L.T4, '--', 'Color', c.blue);
plot(ax, [0 qm], [P.T0max P.T0max], ':', 'Color', c.gray, 'LineWidth', 0.9);
plot(ax, [0 qm], [C.T0star C.T0star], ':', 'Color', c.gray, 'LineWidth', 0.9);
text(ax, 0.04, P.T0max + 95, 'Limit, 1800 K', 'FontSize', 8);
text(ax, 0.04, C.T0star + 150, sprintf('{\\itT}_0^* = %.0f K', C.T0star), 'FontSize', 8);
ylabel(ax, 'Temperature, K');
xlabel(ax, 'Heat addition, MJ/kg');
ylim(ax, [0 2800]);
xlim(ax, [0 qm]);
legend(ax, [h1 h2], {'Stagnation, {\itT}_{0,4}', 'Static, {\itT}_4'}, ...
    'Location', 'southeast', 'FontSize', 8);
tag(ax, 'a)');

% b) pressures
ax = nexttile(tl);
hold(ax, 'on');
shade(ax, qT, qc, qm, [30 110], c);
h1 = plot(ax, q, L.p04/1e3, '-', 'Color', c.ink);
h2 = plot(ax, q, L.p4/1e3, '--', 'Color', c.blue);
ylabel(ax, 'Pressure, kPa');
xlabel(ax, 'Heat addition, MJ/kg');
ylim(ax, [30 110]);
xlim(ax, [0 qm]);
legend(ax, [h1 h2], {'Stagnation, {\itp}_{0,4}', 'Static, {\itp}_4'}, ...
    'Location', 'southwest', 'FontSize', 8);
tag(ax, 'b)');

% c) Mach number
ax = nexttile(tl);
hold(ax, 'on');
shade(ax, qT, qc, qm, [0 1.2], c);
plot(ax, q, L.M4, '-', 'Color', c.ink);
plot(ax, [0 qm], [1 1], ':', 'Color', c.gray, 'LineWidth', 0.9);
plot(ax, qT, res.pts.des.M(4), 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
text(ax, 0.04, 1.06, 'Thermal choking, {\itM}_4 = 1', 'FontSize', 8);
text(ax, qT - 0.05, res.pts.des.M(4) + 0.07, sprintf('%.3f', res.pts.des.M(4)), ...
    'HorizontalAlignment', 'right', 'FontSize', 8);
ylabel(ax, 'Combustor-exit Mach number');
xlabel(ax, 'Heat addition, MJ/kg');
ylim(ax, [0 1.2]);
xlim(ax, [0 qm]);
tag(ax, 'c)');

% d) nozzle exit velocity
ax = nexttile(tl);
hold(ax, 'on');
shade(ax, qT, qc, qm, [600 1700], c);
h1 = plot(ax, q, L.ue_m, '-', 'Color', c.ink);
h2 = plot(ax, q, L.ue_hi, '--', 'Color', c.org, 'LineWidth', 0.9);
plot(ax, q, L.ue_lo, '--', 'Color', c.org, 'LineWidth', 0.9);
h3 = plot(ax, [0 qm], [fs.u fs.u], '-.', 'Color', c.gray, 'LineWidth', 0.9);
ylabel(ax, 'Nozzle-exit velocity, m/s');
xlabel(ax, 'Heat addition, MJ/kg');
ylim(ax, [600 1700]);
xlim(ax, [0 qm]);
legend(ax, [h1 h2 h3], {'{\itp}_e = {\itp}_\infty', ...
    '{\itp}_e = (1 \pm 0.1) {\itp}_\infty', 'Flight speed, {\itu}_\infty'}, ...
    'Location', 'southeast', 'FontSize', 8);
tag(ax, 'd)');

export_pdf(fig, figdir, 'fig_heat');
end

% ==========================================================================
function fig_map(P, res, figdir, c)
%FIG_MAP  Exit velocity over the design plane with the constraints.
D   = res.D;  C = res.C;  pts = res.pts;  L = res.L;
q   = D.q/1e6;
ql  = L.q/1e6;
qT  = C.qT/1e6;
qc  = C.qchoke/1e6;
qm  = P.qmax/1e6;
lev = 700:50:1800;

fig = newfig(6.5, 3.4);
ax  = axes(fig);
hold(ax, 'on');
contourf(ax, q, D.AR, D.ue.', lev, 'LineColor', 'none');
colormap(ax, seqmap(numel(lev) - 1));
clim(ax, [lev(1) lev(end)]);
cb = colorbar(ax);
set(cb, 'FontSize', 9);
ylabel(cb, 'Nozzle-exit velocity, m/s', 'FontSize', 9);
[cc, hc] = contour(ax, q, D.AR, D.ue.', 800:200:1600, 'LineColor', [0.30 0.30 0.30], ...
    'LineWidth', 0.4);
clabel(cc, hc, 'FontSize', 7, 'FontName', 'Times New Roman', ...
    'Color', [0.15 0.15 0.15], 'LabelSpacing', 500);
patch(ax, [qc qm qm qc], [P.ARmin P.ARmin P.ARmax P.ARmax], c.mid, 'EdgeColor', 'none');
text(ax, 0.5*(qc + qm), 0.5*(P.ARmin + P.ARmax), 'No steady solution', ...
    'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

% pressure band: thin outside the temperature limit, outlined inside it
ok = ql < qT;
plot(ax, ql, L.AR_hi, '--', 'Color', c.ink, 'LineWidth', 0.7);
plot(ax, ql, L.AR_lo, '--', 'Color', c.ink, 'LineWidth', 0.7);
h1 = plot(ax, ql, L.AR_m, '-', 'Color', c.ink, 'LineWidth', 0.9);
qq = [ql(ok), qT];
lo = [L.AR_lo(ok), pts.und.AR];
hi = [L.AR_hi(ok), pts.opt.AR];
h2 = plot(ax, [qq, fliplr(qq), qq(1)], [lo, fliplr(hi), lo(1)], '-', ...
    'Color', c.ink, 'LineWidth', 1.6);

% limits on heat addition
plot(ax, [qT qT], [P.ARmin P.ARmax], '-.', 'Color', c.ink, 'LineWidth', 0.9);
plot(ax, [qc qc], [P.ARmin P.ARmax], '-', 'Color', c.ink, 'LineWidth', 0.9);
text(ax, qT - 0.015, P.ARmax - 0.08, '{\itT}_{0,4} = 1800 K', 'Rotation', 90, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 8);
text(ax, qc - 0.015, P.ARmax - 0.08, 'Thermal choking, {\itM}_4 = 1', 'Rotation', 90, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 8);

h3 = plot(ax, qT, pts.des.AR, 'o', 'MarkerSize', 6.5, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 1.0);
h4 = plot(ax, qT, pts.opt.AR, '^', 'MarkerSize', 6.5, 'MarkerFaceColor', c.org, ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
xlabel(ax, 'Heat addition, MJ/kg');
ylabel(ax, 'Nozzle expansion ratio');
xlim(ax, [0 qm]);
ylim(ax, [P.ARmin P.ARmax]);
set(ax, 'Layer', 'top');
legend(ax, [h2 h1 h3 h4], {'Acceptable designs', '{\itp}_e = {\itp}_\infty', ...
    'Recommended design', 'Largest acceptable {\itu}_e'}, 'Location', 'northwest', ...
    'FontSize', 8);
export_pdf(fig, figdir, 'fig_map');
end

% ==========================================================================
function fig_stations(P, res, figdir, c)
%FIG_STATIONS  p, p0, T, T0, and M through the engine at the design point.
des = res.pts.des;
pr  = engine_profile(P, des);
lab = {'\infty', '2', '3', '4', '*', '{\ite}'};

fig = newfig(6.5, 2.55);
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl);
hold(ax, 'on');
plot(ax, pr.x, pr.p0/1e3, '--', 'Color', c.blue);
plot(ax, pr.x, pr.p/1e3, '-', 'Color', c.ink);
plot(ax, pr.xs, des.p0/1e3, 's', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.blue, 'LineWidth', 0.8);
plot(ax, pr.xs, des.p/1e3, 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
set(ax, 'YScale', 'log', 'XTick', pr.xs, 'XTickLabel', lab, 'XGrid', 'on', ...
    'GridColor', [0.6 0.6 0.6], 'GridAlpha', 0.5);
ylim(ax, [5 500]);
xlim(ax, [-0.2 5.2]);
xlabel(ax, 'Station');
ylabel(ax, 'Pressure, kPa');
text(ax, 2.5, 165, 'Stagnation', 'HorizontalAlignment', 'center', 'FontSize', 8);
text(ax, 2.45, 42, 'Static', 'HorizontalAlignment', 'center', 'FontSize', 8);
tag(ax, 'a)');

ax = nexttile(tl);
hold(ax, 'on');
plot(ax, pr.x, pr.T0, '--', 'Color', c.blue);
plot(ax, pr.x, pr.T, '-', 'Color', c.ink);
plot(ax, pr.xs, des.T0, 's', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.blue, 'LineWidth', 0.8);
plot(ax, pr.xs, des.T, 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
set(ax, 'XTick', pr.xs, 'XTickLabel', lab, 'XGrid', 'on', ...
    'GridColor', [0.6 0.6 0.6], 'GridAlpha', 0.5);
ylim(ax, [0 2000]);
xlim(ax, [-0.2 5.2]);
xlabel(ax, 'Station');
ylabel(ax, 'Temperature, K');
text(ax, 1.0, 760, 'Stagnation', 'HorizontalAlignment', 'center', 'FontSize', 8);
text(ax, 0.5, 400, 'Static', 'HorizontalAlignment', 'center', 'FontSize', 8);
tag(ax, 'b)');

ax = nexttile(tl);
hold(ax, 'on');
plot(ax, [-0.2 5.2], [1 1], ':', 'Color', c.gray, 'LineWidth', 0.9);
plot(ax, pr.x, pr.M, '-', 'Color', c.ink);
plot(ax, pr.xs, des.M, 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
set(ax, 'XTick', pr.xs, 'XTickLabel', lab, 'XGrid', 'on', ...
    'GridColor', [0.6 0.6 0.6], 'GridAlpha', 0.5);
ylim(ax, [0 3.5]);
xlim(ax, [-0.2 5.2]);
xlabel(ax, 'Station');
ylabel(ax, 'Mach number');
tag(ax, 'c)');

export_pdf(fig, figdir, 'fig_stations');
end

% ==========================================================================
function fig_nozzle(P, res, figdir, c)
%FIG_NOZZLE  Nozzle trade at the design heat addition and the effect of
%   inlet stagnation-pressure recovery.
N = res.N;  pts = res.pts;  S1 = res.S1;  A = res.A;

fig = newfig(6.5, 2.55);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl);
hold(ax, 'on');
patch(ax, [pts.und.AR pts.opt.AR pts.opt.AR pts.und.AR], [1000 1000 1600 1600], ...
    c.lite, 'EdgeColor', 'none');
h1 = plot(ax, N.AR, N.ue, '-', 'Color', c.ink);
h2 = plot(ax, N.AR, N.ceq, '--', 'Color', c.blue);
h3 = plot(ax, pts.des.AR, pts.des.ue, 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 1.0);
h4 = plot(ax, pts.opt.AR, pts.opt.ue, '^', 'MarkerSize', 6, 'MarkerFaceColor', c.org, ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
text(ax, pts.opt.AR + 0.10, 1590, {'Band,', '|{\itp}_e/{\itp}_\infty - 1| \leq 0.1'}, ...
    'FontSize', 8, 'VerticalAlignment', 'top');
xlabel(ax, 'Nozzle expansion ratio');
ylabel(ax, 'Velocity, m/s');
xlim(ax, [P.ARmin P.ARmax]);
ylim(ax, [1000 1600]);
set(ax, 'Layer', 'top');
legend(ax, [h1 h2 h3 h4], {'Exit velocity', 'Effective exhaust velocity', ...
    'Recommended design', 'Largest acceptable {\itu}_e'}, 'Location', 'south', ...
    'FontSize', 8);
tag(ax, 'a)');

ax = nexttile(tl);
hold(ax, 'on');
plot(ax, S1.pid, S1.ue, '-', 'Color', c.ink);
h1 = plot(ax, A.p0r, pts.des.ue, 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 1.0);
h2 = plot(ax, A.p0r_throat, pts.thr.ue, 'd', 'MarkerSize', 6, 'MarkerFaceColor', c.blue, ...
    'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
xlabel(ax, 'Inlet stagnation-pressure recovery');
ylabel(ax, 'Nozzle-exit velocity, m/s');
xlim(ax, [0.25 1.0]);
ylim(ax, [1250 1600]);
legend(ax, [h1 h2], {sprintf('Shock at {\\itM} = %.2f (baseline)', P.Ms), ...
    sprintf('Shock at inlet throat, {\\itM} = %.2f', A.Mt_started)}, ...
    'Location', 'southeast', 'FontSize', 8);
tag(ax, 'b)');

export_pdf(fig, figdir, 'fig_nozzle');
end

% ==========================================================================
function fig_validation(res, figdir, c)
%FIG_VALIDATION  Convergence of the three numerical procedures.
V = res.V;

fig = newfig(6.5, 2.45);
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl);
hold(ax, 'on');
h2 = plot(ax, V.bis_iter, V.bis_bound, '-', 'Color', c.gray, 'LineWidth', 0.9);
h1 = plot(ax, V.bis_iter, max(V.bis_err, 1e-16), 'o', 'MarkerSize', 3.5, ...
    'MarkerFaceColor', c.ink, 'MarkerEdgeColor', c.ink);
set(ax, 'YScale', 'log', 'YTick', 10.^(-15:5:5));
xlim(ax, [0 42]);
ylim(ax, [1e-15 1e5]);
xlabel(ax, 'Bisection iteration');
ylabel(ax, 'Mach-number error');
legend(ax, [h1 h2], {'Error', 'Bracket half-width'}, 'Location', 'northeast', 'FontSize', 8);
tag(ax, 'a)');

ax = nexttile(tl);
hold(ax, 'on');
ref = V.rk_errM(3)*(V.rk_N(3)./V.rk_N).^4;
h3 = plot(ax, V.rk_N, ref, '-', 'Color', c.gray, 'LineWidth', 0.9);
h1 = plot(ax, V.rk_N, V.rk_errM, 'o', 'MarkerSize', 4, 'MarkerFaceColor', c.ink, ...
    'MarkerEdgeColor', c.ink);
h2 = plot(ax, V.rk_N, V.rk_mom, 's', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', c.blue, 'LineWidth', 0.9);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', [1 10 100 1000], ...
    'YTick', 10.^(-14:6:4));
xlim(ax, [1 1000]);
ylim(ax, [1e-14 1e4]);
xlabel(ax, 'Number of integration steps');
ylabel(ax, 'Error');
legend(ax, [h1 h2 h3], {'{\itM}_4', 'Momentum residual', 'Fourth order'}, ...
    'Location', 'northeast', 'FontSize', 8);
tag(ax, 'b)');

ax = nexttile(tl);
hold(ax, 'on');
dq  = V.gr_dq/1e3;
ref = V.gr_err(3)*dq/dq(3);
h2 = plot(ax, dq, ref, '-', 'Color', c.gray, 'LineWidth', 0.9);
h1 = plot(ax, dq, V.gr_err, 'o', 'MarkerSize', 4, 'MarkerFaceColor', c.ink, ...
    'MarkerEdgeColor', c.ink);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', [1 10 100], 'YTick', [0.1 1 10 100]);
xlim(ax, [1 200]);
ylim(ax, [0.05 200]);
xlabel(ax, 'Heat-addition grid spacing, kJ/kg');
ylabel(ax, 'Exit-velocity error, m/s');
legend(ax, [h1 h2], {'Grid optimum', 'First order'}, 'Location', 'southeast', 'FontSize', 8);
tag(ax, 'c)');

export_pdf(fig, figdir, 'fig_validation');
end

% ==========================================================================
% Helpers
% ==========================================================================
function fig = newfig(w, h)
%NEWFIG  Invisible figure of printed size w-by-h inches with report fonts.
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 w h], ...
    'Color', 'w', ...
    'DefaultAxesFontName', 'Times New Roman', 'DefaultAxesFontSize', 9, ...
    'DefaultTextFontName', 'Times New Roman', 'DefaultTextFontSize', 9, ...
    'DefaultLineLineWidth', 1.3, 'DefaultAxesLineWidth', 0.6, ...
    'DefaultAxesBox', 'on', 'DefaultAxesTickDir', 'in', ...
    'DefaultAxesXColor', [0.1 0.1 0.1], 'DefaultAxesYColor', [0.1 0.1 0.1]);
end

function export_pdf(fig, figdir, name)
%EXPORT_PDF  Saves the figure as a vector PDF and closes it.
exportgraphics(fig, fullfile(figdir, [name '.pdf']), 'ContentType', 'vector');
close(fig);
end

function tag(ax, str)
%TAG  Part label below and to the left of an axes, level with the x label.
drawnow;                                  % let the tiled layout settle
pos = getpixelposition(ax);
dpi = get(groot, 'ScreenPixelsPerInch');
w   = pos(3)/dpi;                         % axes width and height, inches
h   = pos(4)/dpi;
text(ax, -0.36/w, -0.27/h, str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'FontSize', 9);
end

function shade(ax, qT, qc, qm, yl, c)
%SHADE  Marks heat additions above the temperature limit (light) and
%   beyond thermal choking (dark).
patch(ax, [qT qc qc qT], [yl(1) yl(1) yl(2) yl(2)], c.lite, 'EdgeColor', 'none');
patch(ax, [qc qm qm qc], [yl(1) yl(1) yl(2) yl(2)], c.mid, 'EdgeColor', 'none');
set(ax, 'Layer', 'top');
end

function arrow(ax, p0, p1, col)
%ARROW  Straight arrow from p0 to p1 with a filled triangular head.
d  = (p1 - p0)/norm(p1 - p0);
n  = [-d(2), d(1)];
hl = 0.22;
hw = 0.075;
b  = p1 - hl*d;
plot(ax, [p0(1) b(1)], [p0(2) b(2)], '-', 'Color', col, 'LineWidth', 1.0);
patch(ax, [p1(1), b(1) + hw*n(1), b(1) - hw*n(1)], ...
    [p1(2), b(2) + hw*n(2), b(2) - hw*n(2)], col, 'EdgeColor', col);
end

function m = seqmap(n)
%SEQMAP  Single-hue sequential colormap, light to dark blue, n colors.
anchors = [204 227 253; 157 200 247; 106 171 241; 51 140 237; ...
           35 112 205; 23 87 172; 14 61 126]/255;
xi = linspace(1, size(anchors, 1), n);
m  = interp1(1:size(anchors, 1), anchors, xi);
end

function pr = engine_profile(P, s)
%ENGINE_PROFILE  Curves between the station values for fig_stations.
%   The abscissa is schematic: 0 capture plane, 1 normal shock, 2 combustor
%   entrance, 3 combustor exit, 4 nozzle throat, 5 nozzle exit.  Area varies
%   linearly with x inside each isentropic element, and the heat added varies
%   linearly with x inside the combustor.
f    = gasdyn(P.gam);
n    = 41;
Finf = f.FA(P.Minf);
T0i  = s.T0(1);
p0i  = s.p0(1);

xa = linspace(0, 0.6, n);  Aa = linspace(1, P.AtAc, n);
xb = linspace(0.6, 1, n);  Ab = linspace(P.AtAc, s.A(2), n);
x1 = [xa, xb(2:end)];      A1 = [Aa, Ab(2:end)];
M1 = zeros(size(A1));
for k = 1:numel(A1)
    M1(k) = bisect(@(M) f.FA(M) - A1(k)*Finf, 1.0, 10.0, P.tolM);
end

x2 = linspace(1, 2, n);  A2 = linspace(s.A(2), s.A(3), n);
M2 = zeros(size(A2));
F2 = f.FA(s.M(2));
for k = 1:numel(A2)
    M2(k) = bisect(@(M) f.FA(M) - (A2(k)/s.A(2))*F2, 1e-3, 1.0, P.tolM);
end

x3 = linspace(2, 3, n);  qf = linspace(0, s.q, n);
M3 = zeros(1, n);  T03 = zeros(1, n);  p03 = zeros(1, n);
for k = 1:n
    C = ramjet_combustor(P, s.T0(3), s.p0(3), qf(k));
    M3(k) = C.M4;  T03(k) = C.T04;  p03(k) = C.p04;
end

x4 = linspace(3, 4, n);  A4 = linspace(s.A(4), s.A(5), n);
x5 = linspace(4, 5, n);  A5 = linspace(s.A(5), s.A(6), n);
M4 = zeros(1, n);  M5 = zeros(1, n);
for k = 1:n
    M4(k) = bisect(@(M) f.FA(M) - A4(k)/s.A(5), 1e-3, 1.0, P.tolM);
    M5(k) = bisect(@(M) f.FA(M) - A5(k)/s.A(5), 1.0, 10.0, P.tolM);
end

pr.x  = [x1, x2, x3, x4, x5(2:end)];
pr.M  = [M1, M2, M3, M4, M5(2:end)];
pr.T0 = [T0i*ones(size(M1)), T0i*ones(size(M2)), T03, ...
    s.T0(4)*ones(1, n), s.T0(4)*ones(1, n - 1)];
pr.p0 = [p0i*ones(size(M1)), s.p0(2)*ones(size(M2)), p03, ...
    s.p0(4)*ones(1, n), s.p0(4)*ones(1, n - 1)];
pr.T  = pr.T0./f.T0T(pr.M);
pr.p  = pr.p0./f.p0p(pr.M);
pr.xs = [0, 1, 2, 3, 4, 5];
end
