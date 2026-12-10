% wall_source_test.m
% Source over the FULL wall thickness (all wall cells under the patch), as a
% model of a transducer glued on the outside that moves the wall section
% under it as one piece. Thin plate as in plate_test.m: 1.7 mm steel (3 cells),
% water in front, air (rho 12) behind, 40 kHz, v0 = 0.110 m/s, 200 us, CFL 0.15.
%   P1  additive, outer 2 cells of the wall   (reference = current vessel method)
%   F1  additive, full wall thickness (3 cells)
%   F2  dirichlet (ux only), full wall thickness (3 cells)
% Output: table (log), figures_logs/wall_source_test.png, wall_source_test_results.mat

clearvars; close all
kwavePath = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave';
if isempty(which('pstdElastic2D')), addpath(kwavePath); end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');
if ~exist(figDir, 'dir'), mkdir(figDir); end

Nx = 216;  Ny = 216;  dx = 0.5e-3;  PMLSize = 20;
kgrid = kWaveGrid(Nx, dx, Ny, dx);
[I, J] = ndgrid(1:Nx, 1:Ny);
steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;
f0 = 40e3;  v0 = 0.11012;  t_end = 200e-6;  CFL = 0.15;
kgrid.makeTime(steel_cp, CFL, t_end);
t = kgrid.t_array;
sig = v0 * sin(2*pi*f0*t);
win = t >= t_end - 3/f0;   early = t >= 1/f0 & t < 2/f0;
input_args = {'PlotSim', false, 'DataCast', 'single', 'PMLInside', false, ...
              'PMLSize', PMLSize, 'PMLAlpha', 2};

iIn = 108;  nW = 3;  iOut = iIn - nW + 1;       % wall rows iOut..iIn, water from iIn+1
jc = 108;  inPatch = abs(J - jc) <= 20;          % 41 cells = 20.5 mm

wall = I >= iOut & I <= iIn;
medium.sound_speed_compression = 1480 * ones(Nx, Ny);
medium.sound_speed_shear       = zeros(Nx, Ny);
medium.density                 = 1000 * ones(Nx, Ny);
back = I < iOut;                                  % air behind the wall
medium.sound_speed_compression(back) = 343;
medium.density(back)                 = 12;
medium.sound_speed_compression(wall) = steel_cp;
medium.sound_speed_shear(wall)       = steel_cs;
medium.density(wall)                 = steel_rho;

C = struct('name', {'P1 additive, outer 2 wall cells', 'F1 additive, full wall (3 cells)', ...
                    'F2 dirichlet ux, full wall (3 cells)'}, ...
           'mode', {'additive', 'additive', 'dirichlet'}, 'rows', {iOut:iOut+1, iOut:iIn, iOut:iIn});
P = [iOut jc; iOut+1 jc; iIn jc; iIn+1 jc; iIn+2 jc; iOut jc+20; iOut jc+21];
labels = {'wall outer face', 'wall middle', 'wall inner face', 'water, 1 cell front', ...
          'water, 2 cells front', 'outer face, patch edge', 'outer face, next to patch'};
ptIdx = sub2ind([Nx Ny], P(:,1), P(:,2));
sensor.mask = false(Nx, Ny);  sensor.mask(ptIdx) = true;
sensor.record = {'u_non_staggered'};
[~, row] = ismember(ptIdx, find(sensor.mask));
R = struct([]);

for c = 1:numel(C)
    source = struct();
    source.u_mask = ismember(I, C(c).rows) & inPatch;
    source.ux = sig;
    source.u_mode = C(c).mode;
    fprintf('\n=== %s: %d source pixels ===\n', C(c).name, nnz(source.u_mask));
    sd = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
    vn = double(sd.ux_non_staggered(row, :));  vt = double(sd.uy_non_staggered(row, :));
    R(c).name = C(c).name;  R(c).vn = vn;  R(c).vt = vt;
    fin = all(isfinite(vn(:)));
    R(c).stable = fin && max(abs(vn(:))) < 1e3*v0;
    fprintf('  stable: %d (max |vn| = %.3g m/s)\n', R(c).stable, max(abs(vn(:))));
    if ~fin
        bad = find(any(~isfinite(vn), 1), 1);
        big = find(max(abs(vn), [], 1) > 1e3*v0, 1);
        fprintf('  |vn| > 1000 v0 from t = %.1f us, first NaN/Inf at t = %.1f us\n', t(big)*1e6, t(bad)*1e6);
        continue
    end
    fprintf('  %-26s %8s %8s %8s %8s\n', 'point', 'vn/v0', 'vt/v0', 'wf err', 'growth');
    for k = 1:numel(labels)
        a = [fitAmp(vn(k,win), t(win)), fitAmp(vt(k,win), t(win))] / v0;
        wf = rms(vn(k,win) - sig(win)) / rms(sig(win));
        gr = max(abs(vn(k,win))) / max(max(abs(vn(k,early))), eps);
        fprintf('  %-26s %8.3f %8.3f %8.3f %8.2f\n', labels{k}, a, wf, gr);
        R(c).table(k,:) = [a wf gr];
    end
end

fig = figure('Color', 'w', 'Position', [50 50 1100 800]);
tt = t*1e6;
for c = 1:numel(C)
    subplot(numel(C), 1, c);
    v = R(c).vn;  v(~isfinite(v)) = nan;
    plot(tt, sig, 'k--', tt, v(1,:), 'r', tt, v(3,:), 'b', tt, v(4,:), 'm'); grid on;
    if ~R(c).stable, ylim([-1 1]*50*v0); end
    ylabel('v_n [m/s]');
    title([R(c).name ': input (black), outer face (red), inner face (blue), water front (magenta)'], 'FontSize', 8);
end
xlabel('t [\mus]');
print(fig, fullfile(figDir, 'wall_source_test.png'), '-dpng', '-r110');
save(fullfile(scriptDir, 'wall_source_test_results.mat'), 'R', 'C', 'v0', 'f0', 't', 'sig');
fprintf('\nSaved figures_logs/wall_source_test.png and wall_source_test_results.mat\n');

function A = fitAmp(s, tt)
w = 2*pi*40e3;
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
cc = M \ s(:);
A = hypot(cc(1), cc(2));
end
