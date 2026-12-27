function settle_3D(T_END, LOCK_CYC, BLOCK_CYC, NONLIN)
% 3D vessel WITHOUT rubber and foam (water, 1.7 mm steel, air), linear, elastic solver
% (pstdElastic3D_nonlin without BonA = linear pstdElastic3D_peaksnap). Long run to see
% when the field reaches steady state. Geometry, grid, source and sensor points as in
% case2_nonlin_3D.m. Input factor = AMP x calScale of nl3D_elastic_linear_T3ms (same
% model and source), so the results need no scaling.
% Recorded: pressure only (GPU memory), and the 40 kHz complex amplitude of the whole
% field (PATCH L) in windows of LOCK_CYC cycles ending at 3, 5, 7.5 ms and in the last
% two windows of the run.
%   settle_3D(10e-3)               full run (~36 h)
%   settle_3D(0.06e-3, 2, 2)       short smoke test
% NONLIN = true (23 Dec): nonlinear water, B/A = 4.96 in the water only, same source and
%   sensors; lock-in at 40 and 80 kHz; 80 / 120 kHz per block at the sensors; comparison
%   with the linear run settle3D_nolayers_T<ms>ms (must exist). Tag gets '_nonlin'.
%   settle_3D(10e-3, 10, 10, true)
if nargin < 1, T_END = 10e-3; end
if nargin < 2, LOCK_CYC = 10; end
if nargin < 3, BLOCK_CYC = 10; end
if nargin < 4, NONLIN = false; end
code = fileparts(mfilename('fullpath'));  figDir = fullfile(code, 'figures_logs');
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
linTag = sprintf('settle3D_nolayers_T%gms', T_END*1e3);  tag = linTag;  if NONLIN, tag = [tag '_nonlin']; end
logF = fullfile(figDir, [tag '_log.txt']);  if isfile(logF), delete(logF); end
diary(logF);  cleanup = onCleanup(@() diary('off'));
linStr = {'linear', 'nonlinear water (B/A 4.96)'};
fprintf('settle_3D: no layers, %s, elastic, T_END = %.2f ms, started %s\n', linStr{NONLIN + 1}, T_END*1e3, char(datetime('now')));

%% GEOMETRY (as case2_nonlin_3D.m)
f0 = 40000;  numOfEl = 8;  angleSpac = 18;  trRad = 0.055/2;
potDiam = 0.45;  potHeight = 0.28;  trHeight = 0.11;  wallThi = 0.0017;
Rin = potDiam/2;  Rout = Rin + wallThi;  zB = -potHeight/2;  zT = potHeight/2;  zSrc = zB + trHeight;
airMargin = 4e-3;  dx = 1e-3;
Nx = ceil((2*Rout + 2*airMargin)/dx);  while max(factor(Nx + 40)) > 7, Nx = Nx + 1; end
Ny = Nx;
Nz = ceil((potHeight + wallThi + 2*airMargin)/dx);  while max(factor(Nz + 40)) > 7, Nz = Nz + 1; end
kgrid = kWaveGrid(Nx, dx, Ny, dx, Nz, dx);
x_vec = kgrid.x_vec(:);  y_vec = kgrid.y_vec(:);
z_vec = kgrid.z_vec(:) + (zB - wallThi + zT)/2;  Z3 = reshape(z_vec, 1, 1, Nz);
[Xxy, Yxy] = ndgrid(x_vec, y_vec);  Rxy = hypot(Xxy, Yxy);  phiXY = atan2(Yxy, Xxy);
inZwater = Z3 > zB & Z3 <= zT;  inZbot = Z3 > zB - wallThi & Z3 <= zB;  inZside = Z3 > zB - wallThi & Z3 <= zT;
water_mask = (Rxy <= Rin) & inZwater;
steel_mask = ((Rxy > Rin) & (Rxy <= Rout) & inZside) | ((Rxy <= Rout) & inZbot);
air_mask   = ~water_mask & ~steel_mask;

%% MEDIUM (linear)
cp = zeros(Nx, Ny, Nz, 'single');  rho = cp;
cp(water_mask) = 1480;  rho(water_mask) = 1000;
cp(steel_mask) = 5759;  rho(steel_mask) = 7880;
cp(air_mask)   = 343;   rho(air_mask)   = 12;
medium.density = rho;  medium.sound_speed_compression = cp;  clear rho cp
cs = zeros(Nx, Ny, Nz, 'single');  cs(steel_mask) = 3134;  medium.sound_speed_shear = cs;  clear cs
if NONLIN, medium.BonA = nan(Nx, Ny, Nz, 'single');  medium.BonA(water_mask) = 4.96; end   % NaN = linear

%% TIME
kgrid.makeTime(5759, 0.15, T_END);  t = kgrid.t_array;  Nt = numel(t);  dt = kgrid.dt;

%% SOURCE (whole wall thickness under the 55 mm discs, inward normal, u_sig)
angles = deg2rad(angleSpac*((1:numOfEl) - (numOfEl + 1)/2));
wallRing = (Rxy > Rin) & (Rxy <= Rout);
discs = false(Nx, Ny, Nz);  source.u_mask = false(Nx, Ny, Nz);
for n = 1:numOfEl
    dTheta = atan2(sin(phiXY - angles(n)), cos(phiXY - angles(n)));
    inDisc = (Rout*dTheta).^2 + (Z3 - zSrc).^2 <= trRad^2;
    discs = discs | inDisc;
    source.u_mask = source.u_mask | (wallRing & inDisc & inZside);
end
src = find(source.u_mask);  [ixs, iys, ~] = ind2sub([Nx Ny Nz], src);
rS = hypot(x_vec(ixs), y_vec(iys));
v0 = 2*pi*f0*4.3814e-7;
L = load(fullfile(resDir, 'nl3D_elastic_linear_T3ms_results_onerun.mat'), 'AMP', 'calScale');
AMP = L.AMP*L.calScale;
fprintf('Input factor AMP = %.5f x calScale %.5f = %.5f (from the 3 ms linear run; no scaling)\n', L.AMP, L.calScale, AMP);
source.u_mode = 'additive';
source.ux = single(-AMP*x_vec(ixs)./rS);  source.uy = single(-AMP*y_vec(iys)./rS);
source.u_sig = single(v0*sin(2*pi*f0*t));

%% SENSORS (pressure only): focus, water 5 mm inside, 35 mm grid, axis lines
[~, ixf] = min(abs(x_vec));  [~, iyf] = min(abs(y_vec));  [~, izf] = min(abs(z_vec - zSrc));
zLev = izf + (-1:1)*round(8e-3/dx);  inLev = false(1, 1, Nz);  inLev(zLev) = true;
watIdx = find(discs & water_mask & Rxy > Rin - 6e-3 & Rxy <= Rin - 5e-3 & inLev);  clear discs
nStep = round(35e-3/dx);  mon = false(Nx, Ny, Nz);
mon(mod(ixf-1, nStep)+1:nStep:end, mod(iyf-1, nStep)+1:nStep:end, mod(izf-1, nStep)+1:nStep:end) = true;
monIdx = find(mon & water_mask);  clear mon
% (no axis lines here: sensors x steps must stay below 2^31 elements, the size limit of
%  one GPU array; 8820 sensors x 383936 steps failed on 20 Dec)
fIdx = ixf + (iyf-1)*Nx + (izf-1)*Nx*Ny;
sensor.mask = false(Nx, Ny, Nz);  sensor.mask([fIdx; watIdx; monIdx]) = true;
assert(nnz(sensor.mask)*Nt < double(intmax('int32')), ...
    'recorded pressure would have %d x %d elements, above the 2^31 GPU array limit', nnz(sensor.mask), Nt);
sensor.record = {'p', 'p_max_all', 'p_min_all'};
sensor.snap_mask = water_mask;
sIdx = find(sensor.mask);  focusRow = find(sIdx == fIdx);

%% LOCK-IN WINDOWS (whole-field 40 kHz amplitude)
nL = round(LOCK_CYC/f0/dt);
tEnds = [3e-3, 5e-3, 7.5e-3, T_END - LOCK_CYC/f0, T_END];
tEnds = unique(tEnds(tEnds <= T_END + dt/2 & tEnds - LOCK_CYC/f0 >= -dt/2));
starts = max(1, round(tEnds/dt) - nL + 1);
fLock = f0;  if NONLIN, fLock = [f0 2*f0]; end
sensor.lockin = struct('f', fLock, 'starts', starts, 'n', nL);
fprintf('Grid %d x %d x %d, dt %.3f ns, %d steps; sensors %d (pressure only); lock-in windows of %d steps ending at %s ms\n', ...
    Nx, Ny, Nz, dt*1e9, Nt, numel(sIdx), nL, mat2str(round((starts + nL - 1)*dt*1e6)/1e3));

%% RUN
tic;
sd = pstdElastic3D_nonlin(kgrid, medium, source, sensor, 'PlotSim', false, 'DataCast', 'gpuArray-single', ...
    'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2);
tSim = toc;  clear source medium
fprintf('Simulation time: %.1f min (%.3f s per step)\n', tSim/60, tSim/Nt);
P = gather(sd.p);  Pabs = max(abs(gather(sd.p_max_all)), abs(gather(sd.p_min_all)));
snapMax = gather(sd.snap_max_abs);  LA = sd.lock_A(1, :);  LA2 = {};
if NONLIN, LA2 = sd.lock_A(2, :); end   % 80 kHz
clear sd
if any(~isfinite(P(:))), error('Simulation unstable.'); end

%% WHOLE-RUN MAXIMUM (includes the start-up peak)
Pw = Pabs;  Pw(~water_mask) = 0;  [pMax, iM] = max(Pw(:));  clear Pw
[ixm, iym, izm] = ind2sub([Nx Ny Nz], iM);  [~, itM] = max(snapMax);
fprintf('Whole-run max |p| in water %.1f kPa at (%.1f, %.1f, %.1f) mm, t = %.3f ms\n', pMax/1e3, ...
    x_vec(ixm)*1e3, y_vec(iym)*1e3, z_vec(izm)*1e3, t(itM)*1e3);

%% STEADY-STATE CHECK on the sensor points, blocks of BLOCK_CYC cycles
Tb = BLOCK_CYC/f0;  nB = floor(t(end)/Tb + 1e-6);
A = complex(zeros(numel(sIdx), nB));  pBlk = zeros(1, nB);  snapBlk = zeros(1, nB);
H = complex(zeros(numel(sIdx), 3, nB*NONLIN));
for k = 1:nB
    ii = t >= (k-1)*Tb & t < k*Tb;
    M = [cos(2*pi*f0*t(ii)'), sin(2*pi*f0*t(ii)'), ones(nnz(ii), 1)];
    c = M \ double(P(:, ii)).';  A(:, k) = (c(1, :) - 1i*c(2, :)).';
    pBlk(k) = max(abs(P(:, ii)), [], 'all');  snapBlk(k) = max(snapMax(ii));
    if NONLIN   % 40 / 80 / 120 kHz together
        M3 = ones(nnz(ii), 1);
        for n = 1:3, M3 = [M3, cos(2*pi*n*f0*t(ii)'), sin(2*pi*n*f0*t(ii)')]; end %#ok<AGROW>
        c3 = M3 \ double(P(:, ii)).';  H(:, :, k) = (c3(2:2:end, :) - 1i*c3(3:2:end, :)).';
    end
end
rmsv = @(v) sqrt(mean(abs(v).^2));
chg = nan(1, nB);  chgEnd = nan(1, nB);
for k = 2:nB, chg(k) = 100*rmsv(A(:, k) - A(:, k-1))/rmsv(A(:, k)); end
for k = 1:nB, chgEnd(k) = 100*rmsv(A(:, k) - A(:, end))/rmsv(A(:, end)); end
tB = (1:nB)*Tb;  Afoc = abs(A(focusRow, :));  Arms = arrayfun(@(k) rmsv(A(:, k)), 1:nB);
fprintf('\nblock end [ms] | focus 40 kHz [kPa] | rms 40 kHz sensors [kPa] | max|p| sensors [kPa] | max|p| whole water [kPa] | change vs previous [%%] | vs end [%%]\n');
for k = 1:nB
    fprintf('%8.2f | %8.1f | %8.1f | %8.1f | %8.1f | %7.2f | %7.2f\n', tB(k)*1e3, Afoc(k)/1e3, Arms(k)/1e3, ...
        pBlk(k)/1e3, snapBlk(k)/1e3, chg(k), chgEnd(k));
end
for lim = [10 5 2 1]
    k = find(chg > lim, 1, 'last');
    if isempty(k), s = 'from the start'; elseif k == nB, s = 'NOT reached'; else, s = sprintf('after %.2f ms', tB(k)*1e3); end
    fprintf('change per %d cycles stays below %4.1f %%: %s\n', BLOCK_CYC, lim, s);
end

%% WHOLE-FIELD STEADY AMPLITUDE (lock-in)
tLock = (starts + nL - 1)*dt;  Amax = nan(1, numel(LA));  posA = nan(numel(LA), 3);
for w = 1:numel(LA)
    Aw = abs(LA{w});  Aw(~water_mask) = 0;  [Amax(w), i] = max(Aw(:));  [a, b, c] = ind2sub([Nx Ny Nz], i);
    posA(w, :) = [x_vec(a), y_vec(b), z_vec(c)]*1e3;
end
fprintf('\n40 kHz amplitude of the whole water volume (lock-in, %d cycles):\n', LOCK_CYC);
fprintf('  window end [ms] | max amplitude [kPa] at (x, y, z) mm | field change vs last window [%%]\n');
Alast = LA{end};  wm = water_mask;
for w = 1:numel(LA)
    dv = 100*rmsv(LA{w}(wm) - Alast(wm))/rmsv(Alast(wm));
    fprintf('  %8.2f | %8.1f at (%.0f, %.0f, %.0f) | %6.2f\n', tLock(w)*1e3, Amax(w)/1e3, posA(w, :), dv);
end
Asteady = abs(Alast);  Asteady(~water_mask) = 0;
fprintf('Steady (last window) max 40 kHz amplitude %.1f kPa vs whole-run max |p| %.1f kPa (ratio %.2f)\n', ...
    Amax(end)/1e3, pMax/1e3, Amax(end)/pMax);

%% SAVE + FIGURE
save(fullfile(resDir, [tag '_results.mat']), 'T_END', 'AMP', 'tB', 'chg', 'chgEnd', 'Afoc', 'Arms', 'pBlk', 'snapBlk', ...
    'A', 'sIdx', 'tLock', 'Amax', 'posA', 'pMax', 'ixm', 'iym', 'izm', 'snapMax', 't', 'x_vec', 'y_vec', 'z_vec', ...
    'tSim', 'LOCK_CYC', 'BLOCK_CYC', 'NONLIN', 'H', 'focusRow', '-v7.3');
LAs = cellfun(@single, LA, 'UniformOutput', false);  LA2s = cellfun(@single, LA2, 'UniformOutput', false);
save(fullfile(resDir, [tag '_lockin3D.mat']), 'LAs', 'LA2s', 'tLock', 'Pabs', 'water_mask', 'x_vec', 'y_vec', 'z_vec', '-v7.3');
[~, iw] = max(Asteady(:));  [~, ~, izA] = ind2sub([Nx Ny Nz], iw);
fg = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1500 900]);
subplot(2, 3, 1);  semilogy(tB*1e3, chg, 'o-', tB*1e3, chgEnd, 's-');  grid on;  xlabel('t [ms]');  ylabel('field change [%]');
legend(sprintf('vs previous %d cycles', BLOCK_CYC), 'vs end of run');  title(['3D no layers, ' linStr{NONLIN + 1} ': steady-state check']);
subplot(2, 3, 2);  plot(tB*1e3, Afoc/1e3, 'o-', tB*1e3, Arms/1e3, 's-', tB*1e3, snapBlk/1e3, '^-');  grid on;
xlabel('t [ms]');  ylabel('kPa');  legend('focus 40 kHz', 'rms 40 kHz sensors', 'max |p| whole water', 'Location', 'best');
subplot(2, 3, 3);  plot(tLock*1e3, Amax/1e3, 'o-');  grid on;  xlabel('window end [ms]');  ylabel('kPa');
title('max 40 kHz amplitude, whole water');
B = double(Asteady(:, :, izA))'/1e3;  B(~water_mask(:, :, izA)') = nan;
subplot(2, 3, 4);  imagesc(x_vec*1e3, y_vec*1e3, B, 'AlphaData', ~isnan(B));  axis image xy;  colorbar;
title(sprintf('steady 40 kHz amplitude [kPa], z = %.0f mm', z_vec(izA)*1e3));
B = double(squeeze(Asteady(:, iyf, :)))'/1e3;  B(~squeeze(water_mask(:, iyf, :))') = nan;
subplot(2, 3, 5);  imagesc(x_vec*1e3, z_vec*1e3, B, 'AlphaData', ~isnan(B));  axis image xy;  colorbar;
title('steady 40 kHz amplitude [kPa], y = 0');
B = double(Pabs(:, :, izm))'/1e3;  B(~water_mask(:, :, izm)') = nan;
subplot(2, 3, 6);  imagesc(x_vec*1e3, y_vec*1e3, B, 'AlphaData', ~isnan(B));  axis image xy;  colorbar;
title(sprintf('whole-run max|p| [kPa], z = %.0f mm', z_vec(izm)*1e3));
exportgraphics(fg, fullfile(figDir, [tag '.png']), 'Resolution', 110);  close(fg);
% highest |p| anywhere in the water at every time step
fg = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 400]);
plot(t*1e3, snapMax/1e3, 'Color', [0.4 0.4 0.4]);  hold on;  grid on;
plot(t(itM)*1e3, snapMax(itM)/1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);  xlim([0 t(end)*1e3]);
xlabel('Time [ms]');  ylabel('max|p| in water [kPa]');
title(sprintf('Highest |p| anywhere in the water at each moment; absolute maximum %.0f kPa at t = %.4f ms', ...
    snapMax(itM)/1e3, t(itM)*1e3));
print(fg, fullfile(figDir, [tag '_peaktime.png']), '-dpng', '-r130');  close(fg);
if NONLIN
    compareLinear3D(code, figDir, linTag, tag, tB, A, H, Afoc, snapMax, pMax, t, focusRow, sIdx, LA, LA2, tLock, ...
        water_mask, x_vec, y_vec, z_vec, [Nx Ny Nz]);
end
fprintf('SETTLE 3D %s FINISHED OK %s\n', tag, char(datetime('now')));
end

function compareLinear3D(code, figDir, linTag, tag, tB, A, H, Afoc, snapMax, pMax, t, focusRow, sIdx, LA, LA2, tLock, ...
    wm, x_vec, y_vec, z_vec, N)
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
% nonlinear vs linear run (same source, sensors, time steps, lock-in windows)
L = load(fullfile(resDir, [linTag '_results.mat']), 'A', 'Afoc', 'snapMax', 'pMax', 'sIdx', 'tLock');
assert(isequal(L.sIdx, sIdx) && numel(L.snapMax) == numel(snapMax), 'linear run has other sensors / time steps');
LL = load(fullfile(resDir, [linTag '_lockin3D.mat']), 'LAs');
rmsv = @(v) sqrt(mean(abs(v).^2));  nB = numel(tB);  Tb = tB(1);   % tB = (1:nB)*Tb
blkMax = @(s) arrayfun(@(k) max(s(t >= tB(k) - Tb & t < tB(k))), 1:nB);
bL = blkMax(L.snapMax);  bN = blkMax(snapMax);  last2 = tB > tB(end) - 2e-3;
pos = @(i) [x_vec(i(1)), y_vec(i(2)), z_vec(i(3))]*1e3;  sub = @(i) [mod(i-1, N(1))+1, mod(floor((i-1)/N(1)), N(2))+1, floor((i-1)/(N(1)*N(2)))+1];
fprintf('\n===== NONLINEAR vs LINEAR (%s vs %s) =====\n', tag, linTag);
fprintf('whole-run max |p| in water: linear %.1f kPa, nonlinear %.1f kPa, change %+.2f %%\n', L.pMax/1e3, pMax/1e3, 100*(pMax/L.pMax - 1));
fprintf('steady max |p| (block max, mean of the last 2 ms): linear %.1f, nonlinear %.1f kPa, change %+.2f %%\n', ...
    mean(bL(last2))/1e3, mean(bN(last2))/1e3, 100*(mean(bN(last2))/mean(bL(last2)) - 1));
fprintf('focus 40 kHz, last block: linear %.1f, nonlinear %.1f kPa (%+.2f %%); sensor field difference %.2f %%\n', ...
    L.Afoc(end)/1e3, Afoc(end)/1e3, 100*(Afoc(end)/L.Afoc(end) - 1), 100*rmsv(A(:, end) - L.A(:, end))/rmsv(L.A(:, end)));
fprintf('\nwhole water, lock-in windows of 10 cycles:\n');
fprintf('window end [ms] | max 40 kHz lin / nonlin [kPa] (change) | 40 kHz field diff [%%] | max 80 kHz [kPa] at (x,y,z) mm | = %% of max 40 kHz | 80 kHz at the 40 kHz max [%%]\n');
for w = 1:numel(LA)
    A1L = abs(double(LL.LAs{w}));  A1L(~wm) = 0;  A1 = abs(double(LA{w}));  A1(~wm) = 0;  A2 = abs(double(LA2{w}));  A2(~wm) = 0;
    [mL, ~] = max(A1L(:));  [mN, iN] = max(A1(:));  [m2, i2] = max(A2(:));
    d = double(LA{w}(wm)) - double(LL.LAs{w}(wm));
    fprintf('%8.2f | %7.1f / %7.1f (%+.2f %%) | %6.2f | %7.2f at (%.0f, %.0f, %.0f) | %5.2f %% | %5.2f %%\n', tLock(w)*1e3, mL/1e3, mN/1e3, ...
        100*(mN/mL - 1), 100*rmsv(d)/rmsv(double(LL.LAs{w}(wm))), m2/1e3, pos(sub(i2)), 100*m2/mN, 100*A2(iN)/mN);
end
fprintf('\nharmonics at the sensors, %% of the local 40 kHz amplitude, per block:\n');
fprintf('block end [ms] | 80 kHz focus | 80 kHz max over sensors [kPa] | 120 kHz max [kPa]\n');
for k = [4:4:nB nB]
    fprintf('%8.2f | %6.2f %% | %8.2f | %7.3f\n', tB(k)*1e3, 100*abs(H(focusRow, 2, k))/abs(H(focusRow, 1, k)), ...
        max(abs(H(:, 2, k)))/1e3, max(abs(H(:, 3, k)))/1e3);
end
fg = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 450]);
subplot(1, 2, 1);  plot(tB*1e3, bL/1e3, 'o-', tB*1e3, bN/1e3, 's-');  grid on;
xlabel('t [ms]');  ylabel('max |p| in water per 10 cycles [kPa]');  legend('linear', 'nonlinear', 'Location', 'best');
title('3D no layers: linear vs nonlinear');
subplot(1, 2, 2);  plot(tB*1e3, 100*squeeze(abs(H(focusRow, 2, :)) ./ abs(H(focusRow, 1, :))), 'o-');  grid on;
xlabel('t [ms]');  ylabel('80 kHz / 40 kHz at the focus [%]');
exportgraphics(fg, fullfile(figDir, [tag '_vs_linear.png']), 'Resolution', 110);  close(fg);
end
