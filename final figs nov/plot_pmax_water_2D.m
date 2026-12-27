% plot_pmax_water_2D.m
% Redraw the maximum-pressure map of the 2D run from the saved results
% (no simulation), with the vessel wall marked by a dashed line.
scriptDir = fileparts(mfilename('fullpath'));
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
tag  = 'rubfoam_v3air_rho12_';
freq = 40e3;                                    % [Hz]
Rin  = 0.225;  wallThi = 0.0017;                % vessel inner radius, wall [m]

S = load(fullfile(resDir, [tag 'maxmap_onerun.mat']), ...
    'Pabs2D', 'waterOnly_mask', 'x_vec', 'y_vec');
P = S.Pabs2D;  P(~S.waterOnly_mask) = nan;      % water only

fig = figure('Color', 'w', 'Position', [100 100 860 720]);
imagesc(S.x_vec*1e3, S.y_vec*1e3, P'/1e3);
set(gca, 'YDir', 'normal'); axis image; hold on;
colormap(gray);

% the wall is only 1.7 mm thick, so it is drawn as one line at mid-thickness
th = linspace(0, 2*pi, 721);  Rw = (Rin + wallThi/2)*1e3;
hW = plot(Rw*cos(th), Rw*sin(th), '--', 'Color', [1 0.2 0.2], 'LineWidth', 1.5);
lg = legend(hW, 'vessel wall', 'Location', 'northeast');
set(lg, 'Color', 'w', 'TextColor', 'k');

xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('Maximum acoustic pressure max|p|, f = %g kHz (2D model)', freq/1e3));
cb = colorbar;
title(cb, 'kPa');

out = fullfile(scriptDir, 'figures_logs', [tag 'pmax_water_onerun_wall']);
print(fig, [out '.png'], '-dpng', '-r200');
savefig(fig, [out '.fig']);
fprintf('Max %.2f kPa; saved %s.png / .fig\n', max(P(:), [], 'omitnan')/1e3, out);
