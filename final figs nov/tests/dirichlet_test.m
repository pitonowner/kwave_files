% dirichlet_test.m
% Small test of k-Wave velocity sources in pstdElastic2D before using Dirichlet
% on the curved array again:
%   - homogeneous steel half-space (x <= x0) + water (x > x0), straight interface
%   - short prescribed-velocity patch on the steel side of the interface
%   - single 40 kHz sine, purely NORMAL excitation (normal = +x)
%   - sensors at the source and directly next to it, recording u (staggered,
%     = what the Dirichlet condition sets) and u_non_staggered
% For a good Dirichlet source: v_n (= ux) follows the prescribed waveform and
% v_t (= uy) stays near zero; no growth (stable).
%
% Cases: additive vs dirichlet, 1- or 2-cell source layer, uy left free or
% clamped to 0, CFL 0.15 / 0.3. Output: table in the command window / log,
% figure figures_logs/dirichlet_test.png, data dirichlet_test_results.mat

clearvars; close all
kwavePath = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave';
if isempty(which('pstdElastic2D')), addpath(kwavePath); end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% GRID + MEDIUM (same dx and materials as the vessel model)
Nx = 216;  Ny = 216;  dx = 0.5e-3;  PMLSize = 20;     % Nx + 2*PML = 256
kgrid = kWaveGrid(Nx, dx, Ny, dx);
i0 = 108;                                  % last steel row (x index); water from i0+1
steel = false(Nx, Ny);  steel(1:i0, :) = true;

steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;
medium.sound_speed_compression = 1480 * ones(Nx, Ny);
medium.sound_speed_shear       = zeros(Nx, Ny);
medium.density                 = 1000 * ones(Nx, Ny);
medium.sound_speed_compression(steel) = steel_cp;
medium.sound_speed_shear(steel)       = steel_cs;
medium.density(steel)                 = steel_rho;

%% SOURCE / SIGNAL
f0 = 40e3;  v0 = 0.11012;  t_end = 200e-6;           % 8 cycles
jc = Ny/2;  halfL = 20;                              % patch 41 cells = 20.5 mm along y

%% SENSOR POINTS (x index, y index, label)
pts = { i0-1, jc,         'steel, 1 cell behind source (centre)';
        i0,   jc,         'source (centre)';
        i0+1, jc,         'water, 1 cell in front (centre)';
        i0+2, jc,         'water, 2 cells in front (centre)';
        i0,   jc+halfL,   'source (patch edge)';
        i0,   jc+halfL+1, 'steel next to patch edge' };
nP = size(pts, 1);
ptIdx = zeros(nP, 1);
for k = 1:nP, ptIdx(k) = sub2ind([Nx Ny], pts{k,1}, pts{k,2}); end
sensor.mask = false(Nx, Ny);  sensor.mask(ptIdx) = true;
sensor.record = {'u', 'u_non_staggered'};
[~, row] = ismember(ptIdx, find(sensor.mask));       % k-Wave rows = linear-index order

%% CASES
C = struct('name', {}, 'mode', {}, 'thick', {}, 'uy0', {}, 'cfl', {});
C(end+1) = struct('name', 'additive,  1 cell, ux only',      'mode', 'additive',  'thick', 1, 'uy0', false, 'cfl', 0.15);
C(end+1) = struct('name', 'dirichlet, 1 cell, ux only',      'mode', 'dirichlet', 'thick', 1, 'uy0', false, 'cfl', 0.15);
C(end+1) = struct('name', 'dirichlet, 1 cell, ux + uy=0',    'mode', 'dirichlet', 'thick', 1, 'uy0', true,  'cfl', 0.15);
C(end+1) = struct('name', 'dirichlet, 2 cells, ux + uy=0',   'mode', 'dirichlet', 'thick', 2, 'uy0', true,  'cfl', 0.15);
C(end+1) = struct('name', 'dirichlet, 2 cells, ux only',     'mode', 'dirichlet', 'thick', 2, 'uy0', false, 'cfl', 0.15);
C(end+1) = struct('name', 'dirichlet, 1 cell, ux + uy=0, CFL 0.3', 'mode', 'dirichlet', 'thick', 1, 'uy0', true, 'cfl', 0.30);

input_args = {'PlotSim', false, 'DataCast', 'single', 'PMLInside', false, ...
              'PMLSize', PMLSize, 'PMLAlpha', 2};
R = struct([]);

for c = 1:numel(C)
    kgrid.makeTime(steel_cp, C(c).cfl, t_end);
    t = kgrid.t_array;  Nt = numel(t);
    sig = v0 * sin(2*pi*f0*t);

    source = struct();
    source.u_mask = false(Nx, Ny);
    source.u_mask(i0-C(c).thick+1:i0, jc-halfL:jc+halfL) = true;
    source.ux = sig;                                  % one row -> same signal at every source point
    if C(c).uy0, source.uy = zeros(1, Nt); end
    source.u_mode = C(c).mode;

    fprintf('\n=== case %d: %s (dt = %.2f ns, Nt = %d) ===\n', c, C(c).name, kgrid.dt*1e9, Nt);
    try
        sd = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
        ok = true;
    catch e
        fprintf('  ERROR: %s\n', e.message);  ok = false;
    end

    R(c).name = C(c).name;  R(c).t = t;  R(c).sig = sig;  R(c).ok = ok;
    if ~ok, continue; end
    ux  = double(sd.ux(row, :));     uy  = double(sd.uy(row, :));       % staggered
    uxn = double(sd.ux_non_staggered(row, :));  uyn = double(sd.uy_non_staggered(row, :));
    R(c).ux = ux;  R(c).uy = uy;  R(c).uxn = uxn;  R(c).uyn = uyn;

    finiteAll = all(isfinite([ux(:); uy(:)]));
    win = t >= t_end - 3/f0;                          % last 3 cycles
    early = t >= 1/f0 & t < 2/f0;                     % 2nd cycle
    R(c).stable = finiteAll && max(abs([ux(:); uy(:)])) < 1e3*v0;
    fprintf('  stable: %d (all finite %d, max|u| = %.3g m/s)\n', R(c).stable, finiteAll, max(abs([ux(:); uy(:)])));
    if ~finiteAll, continue; end

    fprintf('  %-38s %9s %9s %9s %9s %9s %8s\n', 'point', 'vn/v0', 'vt/v0', 'vn_ns/v0', 'vt_ns/v0', 'wf err', 'growth');
    for k = 1:nP
        Avn  = fitAmp(ux(k, win),  t(win), 2*pi*f0);   Avt  = fitAmp(uy(k, win),  t(win), 2*pi*f0);
        Avnn = fitAmp(uxn(k, win), t(win), 2*pi*f0);   Avtn = fitAmp(uyn(k, win), t(win), 2*pi*f0);
        wfErr = rms(ux(k, win) - sig(win)) / rms(sig(win));    % waveform error vs prescribed
        growth = max(abs(ux(k, win))) / max(max(abs(ux(k, early))), eps);
        fprintf('  %-38s %9.3f %9.3f %9.3f %9.3f %9.3f %8.2f\n', pts{k,3}, Avn/v0, Avt/v0, Avnn/v0, Avtn/v0, wfErr, growth);
        R(c).table(k, :) = [Avn Avt Avnn Avtn wfErr growth] ./ [v0 v0 v0 v0 1 1];
    end
end

%% FIGURE: per case, source centre (vn vs prescribed, vt) and water neighbour
fig = figure('Color', 'w', 'Position', [50 50 1500 1000]);
for c = 1:numel(C)
    if ~R(c).ok || ~isfield(R(c), 'ux') || isempty(R(c).ux), continue; end
    tt = R(c).t*1e6;
    subplot(numel(C), 3, 3*(c-1)+1);
    plot(tt, R(c).sig, 'k--', tt, R(c).ux(2,:), 'r'); grid on;
    ylabel('m/s'); title(sprintf('%d: %s - source: v_n (red), prescribed (black)', c, C(c).name), 'FontSize', 8);
    subplot(numel(C), 3, 3*(c-1)+2);
    plot(tt, R(c).uy(2,:), 'b', tt, R(c).uy(5,:), 'c'); grid on;
    title('v_t at source centre (blue) and patch edge (cyan)', 'FontSize', 8);
    subplot(numel(C), 3, 3*(c-1)+3);
    plot(tt, R(c).sig, 'k--', tt, R(c).ux(3,:), 'm'); grid on;
    title('v_n in water, 1 cell in front (magenta)', 'FontSize', 8);
end
xlabel('t [\mus]');
print(fig, fullfile(figDir, 'dirichlet_test.png'), '-dpng', '-r110');
save(fullfile(scriptDir, 'dirichlet_test_results.mat'), 'R', 'C', 'pts', 'v0', 'f0');
fprintf('\nSaved figures_logs/dirichlet_test.png and dirichlet_test_results.mat\n');

function A = fitAmp(s, tt, w)
% amplitude of the w-component of every row of s (least squares, with offset)
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
cc = M \ s.';
A = hypot(cc(1, :), cc(2, :)).';
end
