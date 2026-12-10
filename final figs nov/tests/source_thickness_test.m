% source_thickness_test.m
% At dx = 0.25 mm: additive source on the outer face of a 1.7 mm steel wall,
% 1 cell (0.25 mm) vs 4 cells (1 mm, as in the vessel scripts).
% Thin plate as in resolution_test.m: water in front, air (rho 12) behind,
% 40 kHz, v0 = 0.110 m/s, 200 us, CFL 0.15.
% Compared: overshoot (face velocity / input), uniformity across the wall
% (spread), zigzag in the water, steadiness (last 3 cycles vs cycles 2-4),
% lateral profile along the patch (uniform piston?).
% Output: table (log), figures_logs/source_thickness_test.png, source_thickness_test_results.mat

clearvars; close all
kwavePath = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave';
if isempty(which('pstdElastic2D')), addpath(kwavePath); end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');
if ~exist(figDir, 'dir'), mkdir(figDir); end
try, gpuDevice; cast = 'gpuArray-single'; catch, cast = 'single'; end

steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;
f0 = 40e3;  v0 = 0.11012;  t_end = 200e-6;  CFL = 0.15;
L = 108e-3;  wallThi = 1.7e-3;  patchL = 20.5e-3;  PMLSize = 20;  dx = 0.25e-3;
Nx = round(L/dx);
while max(factor(Nx + 2*PMLSize)) > 7, Nx = Nx + 1; end
Ny = Nx;
kgrid = kWaveGrid(Nx, dx, Ny, dx);
kgrid.makeTime(steel_cp, CFL, t_end);
t = kgrid.t_array;
sig = v0 * sin(2*pi*f0*t);
win = t >= t_end - 3/f0;   early = t >= 1/f0 & t < 4/f0;
[I, J] = ndgrid(1:Nx, 1:Ny);

nW = round(wallThi/dx);  iIn = round(Nx/2);  iOut = iIn - nW + 1;  jc = round(Ny/2);
halfP = round(patchL/2/dx);  inPatch = abs(J - jc) <= halfP;
wall = I >= iOut & I <= iIn;
medium.sound_speed_compression = 1480 * ones(Nx, Ny);
medium.sound_speed_shear       = zeros(Nx, Ny);
medium.density                 = 1000 * ones(Nx, Ny);
back = I < iOut;
medium.sound_speed_compression(back) = 343;
medium.density(back)                 = 12;
medium.sound_speed_compression(wall) = steel_cp;
medium.sound_speed_shear(wall)       = steel_cs;
medium.density(wall)                 = steel_rho;

% sensors: column through the patch centre (air, wall, 3 mm water) + a row
% along the wall inner face across the patch and beyond
rows = (iOut - 2) : (iIn + round(3e-3/dx));
cols = (jc - halfP - round(5e-3/dx)) : (jc + halfP + round(5e-3/dx));
idxA = sub2ind([Nx Ny], rows(:), jc*ones(numel(rows), 1));
idxB = sub2ind([Nx Ny], iIn*ones(numel(cols), 1), cols(:));
sensor.mask = false(Nx, Ny);  sensor.mask([idxA; idxB]) = true;
sensor.record = {'u_non_staggered'};
[~, rowA] = ismember(idxA, find(sensor.mask));
[~, rowB] = ismember(idxB, find(sensor.mask));

nSs = [1, round(1e-3/dx)];
R = struct([]);
for c = 1:numel(nSs)
    nS = nSs(c);
    source = struct();
    source.u_mask = I >= iOut & I < iOut + nS & inPatch;
    source.ux = sig;
    source.u_mode = 'additive';
    fprintf('\n=== source %d cell(s) = %.2f mm (%d pixels), dx = %.2f mm, wall %d cells, Nt = %d, %s ===\n', ...
        nS, nS*dx*1e3, nnz(source.u_mask), dx*1e3, nW, numel(t), cast);
    tic;
    sd = pstdElastic2D(kgrid, medium, source, sensor, 'PlotSim', false, 'DataCast', cast, ...
                       'PMLInside', false, 'PMLSize', PMLSize, 'PMLAlpha', 2);
    fprintf('  run time %.1f s, stable %d\n', toc, all(isfinite(sd.ux_non_staggered(:))));
    vA = double(gather(sd.ux_non_staggered(rowA, :)));
    vB = double(gather(sd.ux_non_staggered(rowB, :)));
    A  = arrayfun(@(k) fitAmp(vA(k, win), t(win)), 1:numel(rows))' / v0;
    Ae = arrayfun(@(k) fitAmp(vA(k, early), t(early)), 1:numel(rows))' / v0;
    Bl = arrayfun(@(k) fitAmp(vB(k, win), t(win)), 1:numel(cols))' / v0;
    inW = rows(:) >= iOut & rows(:) <= iIn;   wat = rows(:) > iIn;
    x = (rows(:) - iIn) * dx;
    Aw = A(inW);  Awat = A(wat);
    face = A(rows == iIn);
    fprintf('  overshoot: wall inner face |v_n| = %.1f x input\n', face);
    fprintf('  wall per cell (outer -> inner): %s\n', mat2str(round(Aw', 1)));
    fprintf('  wall spread (max-min)/mean = %.1f %%\n', 100*(max(Aw) - min(Aw))/mean(Aw));
    fprintf('  water zigzag = %.1f %%, water at 1 / 3 mm: %.1f / %.1f\n', ...
        100*mean(abs(diff(Awat, 2)))/mean(Awat), interp1(x(wat), Awat, [1 3]*1e-3));
    fprintf('  steadiness: inner face, last 3 cycles / cycles 2-4 = %.3f\n', face / Ae(rows == iIn));
    inP = abs(cols - jc) <= halfP;
    fprintf('  along the patch (inner face): centre %.1f, mean %.1f, min %.1f, max %.1f, edge %.1f; 5 mm outside %.1f\n', ...
        Bl(cols == jc), mean(Bl(inP)), min(Bl(inP)), max(Bl(inP)), Bl(cols == jc + halfP), Bl(end));
    R(c).nS = nS;  R(c).x = x;  R(c).A = A;  R(c).y = (cols(:) - jc)*dx;  R(c).Bl = Bl;  R(c).face = face;
end

fig = figure('Color', 'w', 'Position', [100 100 1200 450]);
subplot(1,2,1);
for c = 1:numel(R), plot(R(c).x*1e3, R(c).A / R(c).face, 'o-'); hold on; end
xline(0, 'k--', 'wall | water'); grid on;
xlabel('distance from wall inner face [mm]'); ylabel('|v_n| / (value at inner face)');
title('Across the wall (normalised)');
legend(arrayfun(@(r) sprintf('source %d cell(s), face = %.0f x input', r.nS, r.face), R, 'UniformOutput', false), 'Location', 'best');
subplot(1,2,2);
for c = 1:numel(R), plot(R(c).y*1e3, R(c).Bl / R(c).face, '.-'); hold on; end
xline([-1 1]*patchL/2*1e3, 'k:'); grid on;
xlabel('y along the wall [mm]'); ylabel('|v_n| / (centre value)');
title('Along the wall inner face (normalised), patch edges dotted');
print(fig, fullfile(figDir, 'source_thickness_test.png'), '-dpng', '-r110');
save(fullfile(scriptDir, 'source_thickness_test_results.mat'), 'R', 'v0', 'f0', 'dx');
fprintf('\nSaved figures_logs/source_thickness_test.png and source_thickness_test_results.mat\n');

function A = fitAmp(s, tt)
w = 2*pi*40e3;
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
cc = M \ s(:);
A = hypot(cc(1), cc(2));
end
