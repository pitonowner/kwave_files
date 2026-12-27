% Pressure vs time, linear and nonlinear, and their difference (nonlinear - linear),
% at the focus and at the axis point nearest the maximum, for the 3 ms runs of
% case2_nonlin_2D.m / case2_nonlin_3D.m (no rubber/foam, same source in both runs).
% Output: figures_logs\nl_diff_time_T3ms.png (whole run) and _last10cyc.png (zoom)
code = fileparts(mfilename('fullpath'));  figDir = fullfile(code, 'figures_logs');
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
cases = {'nl2D_elastic_%s_T3ms_dx1_results.mat', '2D elastic'; ...
         'nl3D_elastic_%s_T3ms_results_onerun.mat', '3D elastic'; ...
         'nl2D_fluid_%s_T3ms_dx1_results.mat', '2D fluid'; ...
         'nl3D_fluid_%s_T3ms_results_onerun.mat', '3D fluid'};
vars = {'pFocus', 'pNear', 'posNear', 't'};  nC = size(cases, 1);  f0 = 40e3;
D = struct([]);
for c = 1:nC
    L = load(fullfile(resDir, sprintf(cases{c, 1}, 'linear')), vars{:});
    N = load(fullfile(resDir, sprintf(cases{c, 1}, 'nonlinear')), vars{:});
    assert(numel(L.t) == numel(N.t) && isequal(L.posNear, N.posNear), '%s: runs do not match', cases{c, 2});
    D(c).t = L.t(:)*1e3;  D(c).name = cases{c, 2};  D(c).pos = L.posNear*1e3;
    D(c).pl = {L.pFocus(:)/1e3, L.pNear(:)/1e3};  D(c).pn = {N.pFocus(:)/1e3, N.pNear(:)/1e3};
end
ptName = {'focus', 'near the maximum'};
for zoom = [false true]
    fg = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1600 1150]);
    tl = tiledlayout(nC, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for c = 1:nC
        t = D(c).t;  sel = true(size(t));  if zoom, sel = t > t(end) - 10/f0*1e3; end
        for k = 1:2
            pl = D(c).pl{k};  pn = D(c).pn{k};  dp = pn - pl;
            last = t > t(end) - 10/f0*1e3;
            rel = 100*sqrt(mean(dp(last).^2))/sqrt(mean(pl(last).^2));
            nexttile;  hold on;  grid on;
            if zoom
                plot(t(sel), pl(sel), 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
                plot(t(sel), pn(sel), '--', 'Color', [0 0.45 0.74], 'LineWidth', 1);
                plot(t(sel), dp(sel), 'r', 'LineWidth', 1.2);
                legend('linear', 'nonlinear', 'nonlinear - linear', 'Location', 'eastoutside');
            else
                yyaxis left;  plot(t, pl, '-', 'Color', [0.7 0.7 0.7]);  ylabel('p linear [kPa]');
                set(gca, 'YColor', [0.4 0.4 0.4]);
                yyaxis right;  plot(t, dp, 'r-');  ylabel('nonlinear - linear [kPa]');  set(gca, 'YColor', 'r');
                m = max(abs(dp));  ylim([-1.1 1.1]*m);
                legend('linear (left axis)', 'nonlinear - linear (right axis)', 'Location', 'northwest');
            end
            if k == 1, where = 'focus (0, 0)'; else, where = sprintf('near max (%s) mm', strjoin(compose('%.0f', D(c).pos), ', ')); end
            title(sprintf('%s, %s: rms difference in the last 10 cycles %.1f %% of linear', D(c).name, where, rel));
            if zoom, ylabel('p [kPa]'); end
            if c == nC, xlabel('t [ms]'); end
            xlim([t(find(sel, 1)) t(end)]);
        end
    end
    if zoom
        title(tl, 'Pressure, linear vs nonlinear water, last 10 cycles of the 3 ms runs (no rubber/foam)');
        fn = 'nl_diff_time_T3ms_last10cyc.png';
    else
        title(tl, 'Pressure, linear and difference nonlinear - linear, 3 ms runs (no rubber/foam)');
        fn = 'nl_diff_time_T3ms.png';
    end
    exportgraphics(fg, fullfile(figDir, fn), 'Resolution', 110);  close(fg);
end
for c = 1:nC
    for k = 1:2
        dp = D(c).pn{k} - D(c).pl{k};
        fprintf('%-11s %-17s max |linear| %7.1f kPa, max |difference| %6.2f kPa (%.1f %%)\n', D(c).name, ptName{k}, ...
            max(abs(D(c).pl{k})), max(abs(dp)), 100*max(abs(dp))/max(abs(D(c).pl{k})));
    end
end
