% plate_test.m
% Additive velocity source on a THIN steel plate (1.7 mm = 3 cells, as the
% vessel wall in v3), water in front, air (rho 12) or water behind.
% Question: does the thin wall explain the 20-60x face-velocity overshoot of
% the vessel model (half-space tests gave only 0.9-3.5x)? And does a source
% layer ADDED on the outer side of the wall (wall itself left passive, like a
% bonded transducer) behave better than source pixels inside the wall?
%   P1  source inside the wall, outer 2 cells      (current vessel method), air behind
%   P2  source inside the wall, outer 1 cell                              , air behind
%   P3  added layer outside the wall, 1 cell (steel properties)           , air behind
%   P4  added layer outside the wall, 2 cells (steel properties)          , air behind
%   P5  as P1 but water behind                     (v2 vessel situation)
% 40 kHz sine, v0 = 0.110 m/s, 200 us, CFL 0.15, normal = +x (towards water).
% Output: table (log), figures_logs/plate_test.png, plate_test_results.mat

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
air_cp = 343;
f0 = 40e3;  v0 = 0.11012;  t_end = 200e-6;  CFL = 0.15;
kgrid.makeTime(steel_cp, CFL, t_end);
t = kgrid.t_array;
sig = v0 * sin(2*pi*f0*t);
win = t >= t_end - 3/f0;   early = t >= 1/f0 & t < 2/f0;
input_args = {'PlotSim', false, 'DataCast', 'single', 'PMLInside', false, ...
              'PMLSize', PMLSize, 'PMLAlpha', 2};

iIn  = 108;            % wall inner face (last steel row, water from iIn+1)
nW   = 3;              % wall thickness in cells (1.7 mm -> 3 cells as in the vessel)
iOut = iIn - nW + 1;   % wall outer face row
jc = 108;  inPatch = abs(J - jc) <= 20;          % 41 cells = 20.5 mm

C = struct('name', {'P1 in wall, 2 cells, air behind', 'P2 in wall, 1 cell, air behind', ...
                    'P3 added layer, 1 cell, air behind', 'P4 added layer, 2 cells, air behind', ...
                    'P5 in wall, 2 cells, water behind'}, ...
           'place', {'in', 'in', 'add', 'add', 'in'}, 'thick', {2, 1, 1, 2, 2}, ...
           'behind', {'air', 'air', 'air', 'air', 'water'});
R = struct([]);

for c = 1:numel(C)
    wall = I >= iOut & I <= iIn;
    if strcmp(C(c).place, 'in')
        srcRows = iOut : iOut + C(c).thick - 1;          % outer cells of the wall
        solid = wall;
    else
        srcRows = iOut - C(c).thick : iOut - 1;          % added layer outside the wall
        solid = wall | (ismember(I, srcRows) & inPatch); % layer only under the patch
    end
    medium = struct();
    medium.sound_speed_compression = 1480 * ones(Nx, Ny);
    medium.sound_speed_shear       = zeros(Nx, Ny);
    medium.density                 = 1000 * ones(Nx, Ny);
    if strcmp(C(c).behind, 'air')
        back = I < iOut & ~solid;
        medium.sound_speed_compression(back) = air_cp;
        medium.density(back)                 = 12;
    end
    medium.sound_speed_compression(solid) = steel_cp;
    medium.sound_speed_shear(solid)       = steel_cs;
    medium.density(solid)                 = steel_rho;

    source = struct();
    source.u_mask = ismember(I, srcRows) & inPatch;
    source.ux = sig;
    source.u_mode = 'additive';

    % sensors: source (outermost source row), wall outer face, wall inner face, water front
    P = [srcRows(1) jc; iOut jc; iIn jc; iIn+1 jc; iIn+2 jc];
    labels = {'source (outer row)', 'wall outer face', 'wall inner face', 'water, 1 cell front', 'water, 2 cells front'};
    ptIdx = sub2ind([Nx Ny], P(:,1), P(:,2));
    sensor = struct('mask', false(Nx, Ny));  sensor.mask(ptIdx) = true;
    sensor.record = {'u_non_staggered'};
    [~, row] = ismember(ptIdx, find(sensor.mask));

    fprintf('\n=== %s: %d source pixels, rows %s, wall rows %d..%d ===\n', ...
        C(c).name, nnz(source.u_mask), mat2str(srcRows), iOut, iIn);
    sd = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
    vn = double(sd.ux_non_staggered(row, :));  vt = double(sd.uy_non_staggered(row, :));
    R(c).name = C(c).name;  R(c).vn = vn;  R(c).vt = vt;
    R(c).stable = all(isfinite(vn(:))) && max(abs(vn(:))) < 1e3*v0;
    fprintf('  stable: %d\n', R(c).stable);
    fprintf('  %-22s %8s %8s %8s %8s\n', 'point', 'vn/v0', 'vt/v0', 'wf err', 'growth');
    for k = 1:numel(labels)
        a = [fitAmp(vn(k,win), t(win)), fitAmp(vt(k,win), t(win))] / v0;
        wf = rms(vn(k,win) - sig(win)) / rms(sig(win));
        gr = max(abs(vn(k,win))) / max(max(abs(vn(k,early))), eps);
        fprintf('  %-22s %8.3f %8.3f %8.3f %8.2f\n', labels{k}, a, wf, gr);
        R(c).table(k,:) = [a wf gr];
    end
end

fig = figure('Color', 'w', 'Position', [50 50 1100 1000]);
tt = t*1e6;
for c = 1:numel(C)
    subplot(numel(C), 1, c);
    plot(tt, sig, 'k--', tt, R(c).vn(1,:), 'r', tt, R(c).vn(3,:), 'b', tt, R(c).vn(4,:), 'm'); grid on;
    ylabel('v_n [m/s]');
    title([R(c).name ': input (black), source (red), wall inner face (blue), water front (magenta)'], 'FontSize', 8);
end
xlabel('t [\mus]');
print(fig, fullfile(figDir, 'plate_test.png'), '-dpng', '-r110');
save(fullfile(scriptDir, 'plate_test_results.mat'), 'R', 'C', 'v0', 'f0', 't', 'sig');
fprintf('\nSaved figures_logs/plate_test.png and plate_test_results.mat\n');

function A = fitAmp(s, tt)
w = 2*pi*40e3;
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
cc = M \ s(:);
A = hypot(cc(1), cc(2));
end
