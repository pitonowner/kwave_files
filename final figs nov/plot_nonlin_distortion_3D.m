% Pressure against time over the whole 3D elastic run (3 ms, no absorbers): linear vs nonlinear water (B/A 4.96).
% Two points: the focus and the point nearest the whole-run maximum.
% For each point: linear and nonlinear pressure on top of each other, and below it the difference.
% All time axes are linked: zooming one panel zooms all.
% Output: figures_logs\nl3D_elastic_T3ms_pressure_time.fig / .png
code = fileparts(mfilename('fullpath'));
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
figDir = fullfile(code, 'figures_logs');
vars = {'pFocus', 'pNear', 'posNear', 't'};
L = load(fullfile(resDir, 'nl3D_elastic_linear_T3ms_results_onerun.mat'), vars{:});
N = load(fullfile(resDir, 'nl3D_elastic_nonlinear_T3ms_results_onerun.mat'), vars{:});
assert(isequal(size(L.t), size(N.t)), 'different time vectors');
tms = L.t(:)*1e3;
pts = {L.pFocus(:)/1e3, N.pFocus(:)/1e3, 'at the focus (0, 0, 0) mm'; ...
       L.pNear(:)/1e3,  N.pNear(:)/1e3,  sprintf('near the maximum (%g, %g, %g) mm', round(L.posNear*1e3, 1))};
fig = figure('Color', 'w', 'Position', [40 40 1700 950], 'Name', '3D pressure: linear vs nonlinear');
tl = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, '3D elastic, no absorbers, whole 3 ms run: linear vs nonlinear water (B/A 4.96)');
ax = gobjects(4, 1);
for k = 1:2
    pl = pts{k, 1};  pn = pts{k, 2};  d = pn - pl;
    ax(2*k-1) = nexttile;
    plot(tms, pl, 'k-', tms, pn, 'r-', 'LineWidth', 0.8);  grid on;
    ylabel('p [kPa]');  title(['pressure ' pts{k, 3}]);
    legend('linear', 'nonlinear', 'Location', 'northeast');
    ax(2*k) = nexttile;
    plot(tms, d, 'b-', 'LineWidth', 0.8);  grid on;
    ylabel('\Delta p [kPa]');
    title(sprintf('difference nonlinear - linear %s (largest %.1f kPa = %.1f %% of the largest linear |p|)', ...
        pts{k, 3}, max(abs(d)), 100*max(abs(d))/max(abs(pl))));
end
xlabel(ax(4), 't [ms]');
linkaxes(ax, 'x');  xlim(ax(1), [0 tms(end)]);
savefig(fig, fullfile(figDir, 'nl3D_elastic_T3ms_pressure_time.fig'));
exportgraphics(fig, fullfile(figDir, 'nl3D_elastic_T3ms_pressure_time.png'), 'Resolution', 110);
fprintf('saved figures_logs\\nl3D_elastic_T3ms_pressure_time.fig and .png\n');
