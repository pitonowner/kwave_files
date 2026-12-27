function plot_nonlin_scale_2D(CASE)
% CASE = 'nolayers' (default): no absorbers, no water absorption;
%        'rubfoam_wabs': rubber + foam and water absorption 0.0022 dB/(MHz^2 cm), linear 1x run of 10 ms.
% 2D, first 10 ms: linear vs nonlinear water (B/A 4.96) at input x1, x10, x100.
% A linear run scales exactly with the input, so "linear at xS" = S x the 1x linear 20 ms run (first 10 ms).
% Nonlinear: x1 = settle_2D_nolayers_T20ms_nonlin.mat (first 10 ms), xS = settle_2D_nolayers_T10ms_nonlin_xS.mat.
% One figure per input level: pressure (linear, nonlinear) and the difference over the whole 10 ms,
% at the focus and at the point nearest to the whole-run maximum. Time axes are linked (zoom one = zoom all).
% Output: figures_logs\settle_2D_nolayers_T10ms_nonlin_x<S>_pressure_time.fig / .png
if nargin < 1, CASE = 'nolayers'; end
code = fileparts(mfilename('fullpath'));
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
figDir = fullfile(code, 'figures_logs');
T_END = 10e-3;  f0 = 40e3;
switch CASE
    case 'nolayers',     linF = 'settle_2D_nolayers_T20ms.mat';      nl1F = 'settle_2D_nolayers_T20ms_nonlin.mat';      pre = 'settle_2D_nolayers_T10ms_nonlin';  ttl = 'no absorbers';
    case 'rubfoam_wabs', linF = 'settle_2D_rubfoam_T10ms_wabs.mat';  nl1F = 'settle_2D_rubfoam_T10ms_wabs_nonlin.mat';  pre = 'settle_2D_rubfoam_T10ms_wabs_nonlin';  ttl = 'rubber + foam, water absorption';
end
L = load(fullfile(resDir, linF), 'pTr', 'trPos', 'trRows', 't');
keep = L.t <= T_END + 1e-12;  tms = L.t(keep);  tms = tms(:)*1e3;
rowsShow = [1 3];   % focus, nearest to the whole-run maximum
fprintf('%s\n', ttl);
fprintf('input | point                         | largest |p| linear | largest |p| nonlinear | largest difference | 80 kHz / 40 kHz, last 10 cycles (lin -> nonlin)\n');
for S = [1 10 100]
    if S == 1, f = fullfile(resDir, nl1F);
    else,      f = fullfile(resDir, sprintf('%s_x%g.mat', pre, S)); end
    if ~isfile(f), fprintf('x%-4g | (not run yet)\n', S);  continue; end
    N = load(f, 'pTr', 'trRows', 't');
    assert(isequal(N.trRows, L.trRows), 'different trace points');
    assert(numel(N.t) >= nnz(keep) && abs(N.t(nnz(keep)) - L.t(nnz(keep))) < 1e-12, 'different time steps');
    u = 1e3;  un = 'kPa';  if S >= 10, u = 1e6;  un = 'MPa'; end
    fig = figure('Color', 'w', 'Position', [40 40 1700 950], 'Name', sprintf('2D pressure x%g: linear vs nonlinear', S));
    tl = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('2D, %s, input x%g, first 10 ms: linear (= %g x the 1x run) vs nonlinear water (B/A 4.96)', ttl, S, S));
    ax = gobjects(4, 1);
    for j = 1:2
        r = rowsShow(j);
        pl = S*double(L.pTr(r, keep))'/u;  pn = double(N.pTr(r, 1:nnz(keep)))'/u;  d = pn - pl;
        if r == 1, nm = sprintf('at the focus (%g, %g) mm', L.trPos(r, :));
        else,      nm = sprintf('near the whole-run maximum (%g, %g) mm', L.trPos(r, :)); end
        ax(2*j-1) = nexttile;
        plot(tms, pl, 'k-', tms, pn, 'r-', 'LineWidth', 0.8);  grid on;
        ylabel(['p [' un ']']);  title(['pressure ' nm]);  legend('linear', 'nonlinear', 'Location', 'northeast');
        ax(2*j) = nexttile;
        plot(tms, d, 'b-', 'LineWidth', 0.8);  grid on;  ylabel(['\Delta p [' un ']']);
        title(sprintf('difference nonlinear - linear %s (largest %.3g %s = %.1f %% of the largest linear |p|)', ...
            nm, max(abs(d)), un, 100*max(abs(d))/max(abs(pl))));
        % 80 kHz / 40 kHz over the last 10 cycles
        w = tms >= tms(end) - 10/f0*1e3;  tt = tms(w)*1e-3;
        M = [ones(nnz(w), 1), cos(2*pi*f0*tt), sin(2*pi*f0*tt), cos(4*pi*f0*tt), sin(4*pi*f0*tt)];
        cl = M \ pl(w);  cn = M \ pn(w);
        fprintf('x%-4g | %-29s | %10.3g %s | %10.3g %s | %10.3g %s (%4.1f %%) | %5.2f %% -> %5.2f %%\n', S, nm(1:min(end, 29)), ...
            max(abs(pl)), un, max(abs(pn)), un, max(abs(d)), un, 100*max(abs(d))/max(abs(pl)), ...
            100*hypot(cl(4), cl(5))/hypot(cl(2), cl(3)), 100*hypot(cn(4), cn(5))/hypot(cn(2), cn(3)));
    end
    xlabel(ax(4), 't [ms]');  linkaxes(ax, 'x');  xlim(ax(1), [0 tms(end)]);
    base = fullfile(figDir, sprintf('%s_x%g_pressure_time', pre, S));
    savefig(fig, [base '.fig']);  exportgraphics(fig, [base '.png'], 'Resolution', 110);  close(fig);
end
end
