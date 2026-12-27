% Highest |p| anywhere in the water at every time step, for the 3D 10 ms run
% without absorbers (settle_3D.m). Same plot as <resTag>peaktime_<RUN_MODE>.png
% from case2_elastic_311_rubfoam_3D.m.
code = fileparts(mfilename('fullpath'));
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
tag  = 'settle3D_nolayers_T10ms';
S = load(fullfile(resDir, [tag '_results.mat']), 'snapMax', 't');   % already scaled (AMP x calScale)
pWaterMax_t = double(S.snapMax);  t = double(S.t);
[pPeak, itPeak] = max(pWaterMax_t);  tPeak = t(itPeak);

figure('Color', 'w', 'Position', [100 100 1000 400]);
plot(t*1e3, pWaterMax_t/1e3, 'Color', [0.4 0.4 0.4]); hold on; grid on;
plot(tPeak*1e3, pPeak/1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
xlim([0 t(end)*1e3]);
xlabel('Time [ms]'); ylabel('max|p| in water [kPa]');
title(sprintf('Highest |p| anywhere in the water at each moment; absolute maximum %.0f kPa at t = %.4f ms', ...
    pPeak/1e3, tPeak*1e3));
print(gcf, fullfile(code, 'figures_logs', [tag '_peaktime.png']), '-dpng', '-r130');
fprintf('peak %.1f kPa at %.4f ms\n', pPeak/1e3, tPeak*1e3);
