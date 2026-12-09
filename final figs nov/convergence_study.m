% Grid convergence study for case2_elastic_311 (uses runCase_elastic.m)
clear; close all;

t_end   = 0.25e-3;                  % enough for the first focal arrival (~0.15 ms)
CFL     = 0.3;
dx_list = [1e-3, 0.5e-3, 0.33e-3];  % add 0.25e-3 if time allows (slow)

res = struct([]);
for k = 1:numel(dx_list)
    tic;
    r = runCase_elastic(dx_list(k), t_end, CFL);
    if isempty(res), res = r; else, res(k) = r; end
    fprintf('dx = %.2f mm | Nx = %d | wall = %.1f cells | src pts = %d | peak = %.1f kPa | %.0f s\n', ...
        r.dx*1e3, r.Nx, r.wallCells, r.nSourcePts, r.peak/1e3, toc);
end

figure; hold on; grid on;
for k = 1:numel(res)
    plot(res(k).t*1e3, res(k).p/1e3, 'LineWidth', 1.5);
end
legend(arrayfun(@(r) sprintf('dx = %.2f mm', r.dx*1e3), res, 'UniformOutput', false), ...
       'Location', 'best');
xlabel('Time [ms]'); ylabel('Pressure at centre [kPa]');
title('Grid convergence: pressure at pot centre');
set(gcf, 'Color', 'w');

% Optional CFL check on the coarsest grid:
% rC = runCase_elastic(dx_list(1), t_end, 0.15);
% fprintf('CFL 0.15 peak = %.1f kPa\n', rC.peak/1e3);
