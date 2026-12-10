% resolution_test.m
% Does the cell-to-cell zigzag of the velocity across the thin wall disappear
% on a finer grid? Thin plate as in plate_test.m / wall_source_test.m:
% 1.7 mm steel, water in front, air (rho 12) behind, additive source on the
% outer 1 mm of the wall, 40 kHz, v0 = 0.110 m/s, 200 us, CFL 0.15.
%   dx = 0.5 mm  -> wall 3 cells, source 2 cells  (current vessel grid)
%   dx = 0.25 mm -> wall 7 cells, source 4 cells
% A 1.7 mm wall at 40 kHz (lambda_steel = 144 mm) must move uniformly through
% its thickness, so the spread (max-min)/mean of |v_n| across the wall should be ~0.
% Output: table (log), figures_logs/resolution_test.png, resolution_test_results.mat

clearvars; close all
kwavePath = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave';
if isempty(which('pstdElastic2D')), addpath(kwavePath); end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');
if ~exist(figDir, 'dir'), mkdir(figDir); end
try, gpuDevice; cast = 'gpuArray-single'; catch, cast = 'single'; end

steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;
f0 = 40e3;  v0 = 0.11012;  t_end = 200e-6;  CFL = 0.15;
L = 108e-3;  wallThi = 1.7e-3;  srcThi = 1e-3;  patchL = 20.5e-3;  PMLSize = 20;
dxs = [0.5e-3, 0.25e-3];
R = struct([]);

for c = 1:numel(dxs)
    dx = dxs(c);
    Nx = round(L/dx);
    while max(factor(Nx + 2*PMLSize)) > 7, Nx = Nx + 1; end   % FFT-friendly size
    Ny = Nx;
    kgrid = kWaveGrid(Nx, dx, Ny, dx);
    kgrid.makeTime(steel_cp, CFL, t_end);
    t = kgrid.t_array;
    sig = v0 * sin(2*pi*f0*t);
    win = t >= t_end - 3/f0;
    [I, J] = ndgrid(1:Nx, 1:Ny);

    nW = round(wallThi/dx);  nS = round(srcThi/dx);
    iIn = round(Nx/2);  iOut = iIn - nW + 1;  jc = round(Ny/2);
    inPatch = abs(J - jc) <= round(patchL/2/dx);
    wall = I >= iOut & I <= iIn;
    medium = struct();
    medium.sound_speed_compression = 1480 * ones(Nx, Ny);
    medium.sound_speed_shear       = zeros(Nx, Ny);
    medium.density                 = 1000 * ones(Nx, Ny);
    back = I < iOut;
    medium.sound_speed_compression(back) = 343;
    medium.density(back)                 = 12;
    medium.sound_speed_compression(wall) = steel_cp;
    medium.sound_speed_shear(wall)       = steel_cs;
    medium.density(wall)                 = steel_rho;

    source = struct();
    source.u_mask = I >= iOut & I < iOut + nS & inPatch;
    source.ux = sig;
    source.u_mode = 'additive';

    rows = (iOut - 2) : (iIn + round(3e-3/dx));          % 2 air cells, wall, 3 mm water
    ptIdx = sub2ind([Nx Ny], rows(:), jc*ones(numel(rows), 1));
    sensor = struct('mask', false(Nx, Ny));  sensor.mask(ptIdx) = true;
    sensor.record = {'u_non_staggered'};
    [~, row] = ismember(ptIdx, find(sensor.mask));

    fprintf('\n=== dx = %.3f mm: grid %d x %d, wall %d cells, source %d cells, dt = %.2f ns, Nt = %d, %s ===\n', ...
        dx*1e3, Nx, Ny, nW, nS, kgrid.dt*1e9, numel(t), cast);
    tic;
    sd = pstdElastic2D(kgrid, medium, source, sensor, 'PlotSim', false, 'DataCast', cast, ...
                       'PMLInside', false, 'PMLSize', PMLSize, 'PMLAlpha', 2);
    fprintf('  run time %.1f s\n', toc);
    vn = double(gather(sd.ux_non_staggered(row, :)));
    A = zeros(numel(rows), 1);
    for k = 1:numel(rows), A(k) = fitAmp(vn(k, win), t(win)); end
    x = (rows(:) - iIn) * dx;                              % 0 = wall inner face, <0 inside wall
    inWall = rows(:) >= iOut & rows(:) <= iIn;
    Aw = A(inWall) / v0;
    spread = (max(Aw) - min(Aw)) / mean(Aw);
    water = rows(:) > iIn;
    Awat = A(water) / v0;
    zz = mean(abs(diff(Awat, 2))) / mean(Awat);            % zigzag in the water (2nd difference)
    fprintf('  stable: %d\n', all(isfinite(vn(:))));
    fprintf('  wall |v_n|/v0 per cell (outer -> inner): %s\n', mat2str(round(Aw', 1)));
    fprintf('  wall spread (max-min)/mean = %.1f %%\n', 100*spread);
    fprintf('  water |v_n|/v0 at 0.5 / 1 / 2 / 3 mm: %.1f / %.1f / %.1f / %.1f\n', ...
        interp1(x(water), Awat, [0.5 1 2 3]*1e-3, 'linear', 'extrap'));
    fprintf('  water zigzag (mean |2nd difference| / mean) = %.1f %%\n', 100*zz);
    R(c).dx = dx;  R(c).x = x;  R(c).A = A/v0;  R(c).inWall = inWall;  R(c).spread = spread;  R(c).zz = zz;
end

fig = figure('Color', 'w', 'Position', [100 100 900 500]);
mk = {'o-', 's-'};
for c = 1:numel(R)
    plot(R(c).x*1e3, R(c).A, mk{c}, 'LineWidth', 1.2); hold on;
end
xline(0, 'k--', 'wall | water');
xline(-(round(wallThi/dxs(1))-1)*dxs(1)*1e3, 'k:', 'outer face (dx 0.5)');
grid on; xlabel('distance from wall inner face [mm]  (<0 = in the wall)'); ylabel('|v_n| / v_0');
legend(arrayfun(@(r) sprintf('dx = %.2f mm (spread in wall %.0f %%)', r.dx*1e3, 100*r.spread), R, 'UniformOutput', false), ...
       'Location', 'best');
title('Normal velocity amplitude across the wall and into the water (additive source, outer 1 mm)');
print(fig, fullfile(figDir, 'resolution_test.png'), '-dpng', '-r110');
save(fullfile(scriptDir, 'resolution_test_results.mat'), 'R', 'v0', 'f0');
fprintf('\nSaved figures_logs/resolution_test.png and resolution_test_results.mat\n');

function A = fitAmp(s, tt)
w = 2*pi*40e3;
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
cc = M \ s(:);
A = hypot(cc(1), cc(2));
end
