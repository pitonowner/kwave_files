% Pressure vs time, linear and nonlinear water, and the difference (nonlinear - linear),
% 2D 20 ms runs of settle_2D.m without rubber/foam (same source, sensors, time steps).
% Three points: focus, largest steady 40 kHz amplitude, nearest to the whole-run maximum.
% Columns: whole run (difference on the right axis) | 10 cycles around the start-up
% maximum | last 10 cycles.  Output: figures_logs\settle_2D_<case>_nonlin_diff_time.png
CASE = 'nolayers_T20ms';
code = fileparts(mfilename('fullpath'));  f0 = 40e3;  T10 = 10/f0*1e3;   % ms
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
L = load(fullfile(resDir, ['settle_2D_' CASE '.mat']), 'pTr', 'trPos', 'trName', 'trRows', 't');
N = load(fullfile(resDir, ['settle_2D_' CASE '_nonlin.mat']), 'pTr', 'trRows', 't');
assert(isequal(L.trRows, N.trRows) && numel(L.t) == numel(N.t), 'runs do not match');
t = double(L.t(:))*1e3;  nP = size(L.pTr, 1);
fg = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1800 900]);
tl = tiledlayout(nP, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nP
    pl = double(L.pTr(k, :)')/1e3;  pn = double(N.pTr(k, :)')/1e3;  dp = pn - pl;
    [~, im] = max(abs(pl));  where = sprintf('%s (%.0f, %.0f) mm', L.trName{k}, L.trPos(k, :));
    last = t > t(end) - T10;  rel = 100*sqrt(mean(dp(last).^2))/sqrt(mean(pl(last).^2));
    nexttile;  yyaxis left;  plot(t, pl, '-', 'Color', [0.7 0.7 0.7]);  ylabel('p linear [kPa]');
    set(gca, 'YColor', [0.4 0.4 0.4]);
    yyaxis right;  plot(t, dp, 'r-');  ylabel('nonlinear - linear [kPa]');  set(gca, 'YColor', 'r');
    ylim([-1.1 1.1]*max(abs(dp)));  grid on;  xlim([0 t(end)]);
    title(sprintf('%s: whole run', where));
    for w = 1:2
        if w == 1, sel = abs(t - t(im)) <= T10/2;  s = sprintf('around the start-up max (t = %.2f ms)', t(im));
        else, sel = last;  s = sprintf('last 10 cycles, rms difference %.1f %% of linear', rel); end
        nexttile;  hold on;  grid on;
        plot(t(sel), pl(sel), 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
        plot(t(sel), pn(sel), '--', 'Color', [0 0.45 0.74], 'LineWidth', 1);
        plot(t(sel), dp(sel), 'r', 'LineWidth', 1.2);  xlim([t(find(sel, 1)) t(find(sel, 1, 'last'))]);
        ylabel('p [kPa]');  title(s);
        if w == 2 && k == 1, legend('linear', 'nonlinear', 'nonlinear - linear', 'Location', 'eastoutside'); end
    end
    fprintf('%-32s max |linear| %7.1f kPa; max |difference| %6.2f kPa (%.2f %%); last 10 cycles: rms difference %.2f %%\n', ...
        where, max(abs(pl)), max(abs(dp)), 100*max(abs(dp))/max(abs(pl)), rel);
end
xlabel(tl, 't [ms]');
title(tl, sprintf('2D %s: pressure, linear vs nonlinear water (B/A 4.96)', strrep(CASE, '_', ' ')));
exportgraphics(fg, fullfile(code, 'figures_logs', ['settle_2D_' CASE '_nonlin_diff_time.png']), 'Resolution', 110);  close(fg);
