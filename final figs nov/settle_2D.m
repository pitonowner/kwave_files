function settle_2D(NOLAYERS, T_END, NONLIN, SCALE, WABS)
% How long until the 2D vessel reaches steady state? Geometry and source as in
% source_test_2D.m ('full' wall source, 1 mm grid, air outside, ONE input factor per
% transducer from source_test_2D_full_dx1.mat). Linear, elastic (pstdElastic2D).
%   NOLAYERS = false: with rubber and foam;  true: steel only (no absorbers)
% Steady-state measure, the same as in the 3D runs: 40 kHz amplitude and phase fitted
% at every water sensor point over blocks of 10 cycles (0.25 ms);
%   change = rms|A_k - A_(k-1)| / rms|A_k|   (rms over the points)
% Outputs: settle_2D_<tag>.mat, figures_logs\settle_2D_<tag>_log.txt and .png
%   e.g.  settle_2D(false, 20e-3);  settle_2D(true, 20e-3)
% NONLIN = true: nonlinear water (B/A = 4.96 in the water only, pstdElastic2D_nonlin),
%   same source and sensors; tag gets '_nonlin'. Adds 80 / 120 kHz per block and a
%   comparison with the linear run of the same case (settle_2D_<tag>.mat must exist).
% SCALE (27 Dec): input amplitude factor (default 1); tag gets '_x<SCALE>'. With SCALE ~= 1
%   the comparison with the linear run is skipped (a linear run scales exactly: compare
%   with SCALE x the 1x linear run, see plot_nonlin_scale_2D.m); the time-trace points are
%   taken from the 1x linear 20 ms run of the same case if it exists.
if nargin < 1, NOLAYERS = false; end
if nargin < 2, T_END = 20e-3; end
if nargin < 3, NONLIN = false; end
if nargin < 4, SCALE = 1; end
if nargin < 5, WABS = false; end   % true: water absorption 0.0022 dB/(MHz^2 cm) (real water), tag gets '_wabs'
code = fileparts(mfilename('fullpath'));
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
tags = {'rubfoam', 'nolayers'};  tag = sprintf('%s_T%gms', tags{NOLAYERS + 1}, T_END*1e3);
if WABS, tag = [tag '_wabs']; end
linTag = tag;  if NONLIN, tag = [tag '_nonlin']; end
if SCALE ~= 1   % linear reference: same length if it exists, else the 1x 20 ms run
    tag = sprintf('%s_x%g', tag, SCALE);
    if ~isfile(fullfile(resDir, ['settle_2D_' linTag '.mat'])), linTag = sprintf('%s_T20ms', tags{NOLAYERS + 1}); end
end
logF = fullfile(code, 'figures_logs', ['settle_2D_' tag '_log.txt']);
if isfile(logF), delete(logF); end
diary(logF);  cleanup = onCleanup(@() diary('off'));
fprintf('settle_2D: %s, T_END = %.1f ms, nonlinear water %d, input x%g, water absorption %d, started %s\n', tags{NOLAYERS + 1}, T_END*1e3, ...
    NONLIN, SCALE, WABS, char(datetime('now')));

%% GRID, MATERIALS (as source_test_2D.m)
dx = 1e-3;  Nx = round(0.52/dx);  while max(factor(Nx + 40)) > 7, Nx = Nx + 1; end
Ny = Nx;  kgrid = kWaveGrid(Nx, dx, Ny, dx);
f0 = 40e3;  numOfEl = 8;  angleSpac = 18;  trDiam = 0.055;  arrayRadius = 0.45/2;
wallThi = 0.0017;  Rout = arrayRadius + wallThi;  AIR_RHO = 12;
x_vec = kgrid.x_vec(:);  y_vec = kgrid.y_vec(:);
[Xxy, Yxy] = ndgrid(x_vec, y_vec);  Rxy = hypot(Xxy, Yxy);
water_mask = Rxy <= arrayRadius;  outer_mask = Rxy <= Rout;  steel_mask = outer_mask & ~water_mask;
air_mask = ~outer_mask;
medium.sound_speed_compression = 1480*ones(Nx, Ny);  medium.sound_speed_shear = zeros(Nx, Ny);
medium.density = 1000*ones(Nx, Ny);
medium.sound_speed_compression(steel_mask) = 5759;  medium.sound_speed_shear(steel_mask) = 3134;
medium.density(steel_mask) = 7880;
medium.sound_speed_compression(air_mask) = 343;  medium.density(air_mask) = AIR_RHO;
medium.alpha_coeff_compression = zeros(Nx, Ny);  medium.alpha_coeff_shear = zeros(Nx, Ny);
angles_deg = -(angleSpac*(numOfEl-1)/2):angleSpac:(angleSpac*(numOfEl-1)/2);  angles = deg2rad(angles_deg);
t_foam = 13e-3;  rho_foam = 93.04;  c_foam = 60;   eta_foam = 0.1;
alpha_foam = 20*log10(exp(1))*(2*pi*f0*eta_foam/(2*c_foam))/100/(f0/1e6)^2;
t_rub = 4e-3;  rho_rub = 1435.8;  c_rub = 1250;  eta_rub = 0.2;
alpha_rub = 20*log10(exp(1))*(2*pi*f0*eta_rub/(2*c_rub))/100/(f0/1e6)^2;
phi = atan2(Yxy, Xxy);  dphi = angle(exp(1i*(phi - deg2rad(mean(angles_deg) + 180))));
inArc = abs(dphi) <= deg2rad(97);  R1 = arrayRadius - t_rub;  R2 = R1 - t_foam;  tol = 1e-6*dx;
rub_mask  = (Rxy >= R1 - tol) & inArc & water_mask;
foam_mask = (Rxy >= R2 - tol & Rxy < R1 - tol) & inArc & water_mask;
if NOLAYERS, rub_mask(:) = false;  foam_mask(:) = false; end
medium.sound_speed_compression(rub_mask) = c_rub;  medium.density(rub_mask) = rho_rub;
medium.alpha_coeff_compression(rub_mask) = alpha_rub;
medium.sound_speed_compression(foam_mask) = c_foam;  medium.density(foam_mask) = rho_foam;
medium.alpha_coeff_compression(foam_mask) = alpha_foam;
wat = water_mask & ~rub_mask & ~foam_mask;
fprintf('rubber cells %d, foam cells %d\n', nnz(rub_mask), nnz(foam_mask));
if WABS, medium.alpha_coeff_compression(wat) = 0.0022;  fprintf('water absorption 0.0022 dB/(MHz^2 cm)\n'); end
if NONLIN, medium.BonA = nan(Nx, Ny);  medium.BonA(wat) = 4.96; end   % NaN = linear node

%% TIME, SOURCE (full wall, one input factor per transducer from the 2D source test)
kgrid.makeTime(5759, 0.15, T_END);  t = kgrid.t_array;  Nt = numel(t);
S = load(fullfile(resDir, 'source_test_2D_full_dx1.mat'), 'shared');  AMP = S.shared.AMP(:);
thetaGrid = atan2(Yxy, Xxy);  source.u_mask = false(Nx, Ny);  elOf = zeros(Nx, Ny);
for n = 1:numOfEl
    dT = atan2(sin(thetaGrid - angles(n)), cos(thetaGrid - angles(n)));
    pm = steel_mask & ((Rout*dT).^2 <= (trDiam/2)^2);
    source.u_mask = source.u_mask | pm;  elOf(pm) = n;
end
v0 = 2*pi*f0*4.3814e-7;  source.u_mode = 'additive';
sp = find(source.u_mask);  [ixs, iys] = ind2sub([Nx Ny], sp);  rS = hypot(x_vec(ixs), y_vec(iys));
sig = single(SCALE*v0*sin(2*pi*f0*t));
source.ux = single(-AMP(elOf(sp)).*x_vec(ixs)./rS)*sig;
source.uy = single(-AMP(elOf(sp)).*y_vec(iys)./rS)*sig;
fprintf('AMP (one factor for all) %s; %d steps, dt %.3f ns\n', mat2str(AMP(1), 5), Nt, kgrid.dt*1e9);

%% SENSORS: water grid every 10 mm + every 2 mm in |x|,|y| <= 30 mm (central peaks)
g = false(Nx, Ny);  [~, ic] = min(abs(x_vec));
g(mod(ic-1, 10)+1:10:end, mod(ic-1, 10)+1:10:end) = true;
[IX, IY] = ndgrid(1:Nx, 1:Ny);
g(abs(Xxy) <= 30e-3 & abs(Yxy) <= 30e-3 & mod(IX - ic, 2) == 0 & mod(IY - ic, 2) == 0) = true;
sensor.mask = g & wat;  sensor.record = {'p', 'p_max_all', 'p_min_all'};
sensor.snap_mask = wat;   % highest |p| in the water at every step (pstdElastic2D_snap)
idx = find(sensor.mask);  iFoc = find(idx == sub2ind([Nx Ny], ic, ic));
fprintf('sensor points %d (focus included: %d)\n', numel(idx), ~isempty(iFoc));

%% RUN
tic;
if NONLIN, solver = @pstdElastic2D_nonlin; else, solver = @pstdElastic2D_snap; end
d = solver(kgrid, medium, source, sensor, 'PlotSim', false, 'DataCast', 'gpuArray-single', ...
    'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2);
P = gather(d.p);  Pmax = max(abs(gather(d.p_max_all)), abs(gather(d.p_min_all)));
snapMax = d.snap_max_abs;  clear d
tSim = toc;  fprintf('simulation time %.1f min\n', tSim/60);
if any(~isfinite(P(:))), error('Simulation unstable.'); end
Pmap = nan(Nx, Ny);  Pmap(wat) = Pmax(wat);  [pMaxAll, im] = max(Pmap(:));
[a, b] = ind2sub([Nx Ny], im);
fprintf('max|p| in water over the whole run %.1f kPa at (%.0f, %.0f) mm\n', pMaxAll/1e3, x_vec(a)*1e3, y_vec(b)*1e3);

%% STEADY-STATE ANALYSIS, blocks of 10 cycles
T0 = 1/f0;  Tb = 10*T0;  nB = floor(t(end)/Tb + 1e-6);
A = complex(zeros(numel(idx), nB));  pBlk = zeros(1, nB);  H = complex(zeros(numel(idx), 3, nB));
for k = 1:nB
    ii = t >= (k-1)*Tb & t < k*Tb;
    M = [cos(2*pi*f0*t(ii)'), sin(2*pi*f0*t(ii)'), ones(nnz(ii), 1)];
    c = M \ double(P(:, ii)).';
    A(:, k) = (c(1, :) - 1i*c(2, :)).';
    pBlk(k) = max(max(abs(P(:, ii)), [], 2));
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
tB = (1:nB)*Tb;  Afoc = abs(A(iFoc, :));  Arms = arrayfun(@(k) rmsv(A(:, k)), 1:nB);
fprintf('\nblock end [ms] | focus 40 kHz [kPa] | rms 40 kHz over points [kPa] | max|p| in block [kPa] | change vs previous block [%%] | vs end [%%]\n');
for k = 1:nB
    fprintf('%9.2f | %8.1f | %8.1f | %8.1f | %7.2f | %7.2f\n', tB(k)*1e3, Afoc(k)/1e3, Arms(k)/1e3, pBlk(k)/1e3, chg(k), chgEnd(k));
end
for lim = [10 5 2 1]
    k = find(chg > lim, 1, 'last');
    if isempty(k), s = 'from the start'; elseif k == nB, s = 'NOT reached'; else, s = sprintf('after %.2f ms', tB(k)*1e3); end
    fprintf('change per 10 cycles stays below %4.1f %%: %s\n', lim, s);
end
% exponential fit of the change rate over the second half of the run
h = tB > tB(end)/2 & chg > 0;
pf = polyfit(tB(h), log(chg(h)), 1);
fprintf('change rate in the second half: falls by %.1f %% per ms (time constant %.2f ms)\n', ...
    100*(1 - exp(pf(1)*1e-3)), -1/pf(1)*1e3);

% p(t) at three sensors (24 Dec): focus, largest steady 40 kHz amplitude, nearest to the whole-run maximum
[ixS, iyS] = ind2sub([Nx Ny], idx);  [~, iSt] = max(abs(A(:, end)));
[~, iMx] = min(hypot(x_vec(ixS) - x_vec(a), y_vec(iyS) - y_vec(b)));
trRows = [iFoc; iSt; iMx];
if NONLIN && isfile(fullfile(resDir, ['settle_2D_' linTag '.mat']))   % same points as the linear run, if it saved them
    Lw = whos('-file', fullfile(resDir, ['settle_2D_' linTag '.mat']));
    if any(strcmp({Lw.name}, 'trRows')), Ltr = load(fullfile(resDir, ['settle_2D_' linTag '.mat']), 'trRows');  trRows = Ltr.trRows; end
end
pTr = single(P(trRows, :));
trPos = [x_vec(ixS(trRows)), y_vec(iyS(trRows))]*1e3;   % mm
trName = {'focus', 'largest steady 40 kHz', 'nearest to the whole-run max'};
save(fullfile(resDir, ['settle_2D_' tag '.mat']), 'NOLAYERS', 'T_END', 'tB', 'chg', 'chgEnd', 'Afoc', 'Arms', ...
    'pBlk', 'A', 'idx', 'Pmap', 'pMaxAll', 'x_vec', 'y_vec', 'AMP', 'tSim', 'snapMax', 't', 'NONLIN', 'H', ...
    'pTr', 'trPos', 'trName', 'trRows', 'SCALE', 'WABS', '-v7.3');
[pk, itk] = max(snapMax);
fprintf('highest |p| in the water (per step): %.1f kPa at t = %.4f ms (map value %.1f kPa)\n', ...
    pk/1e3, t(itk)*1e3, pMaxAll/1e3);
fg = figure('Visible', 'off', 'Position', [50 50 1300 450]);
subplot(1, 3, 1);  semilogy(tB*1e3, chg, 'o-', tB*1e3, chgEnd, 's-');  grid on;
xlabel('t [ms]');  ylabel('field change [%]');  legend('vs previous 10 cycles', 'vs end of run');
title(['2D ' tags{NOLAYERS + 1} ': steady-state check']);
subplot(1, 3, 2);  plot(tB*1e3, Afoc/1e3, 'o-', tB*1e3, Arms/1e3, 's-', tB*1e3, pBlk/1e3, '^-');  grid on;
xlabel('t [ms]');  ylabel('kPa');  legend('focus 40 kHz', 'rms 40 kHz over points', 'max |p| in block', 'Location', 'best');
subplot(1, 3, 3);  imagesc(x_vec*1e3, y_vec*1e3, Pmap'/1e3);  axis image xy;  cb = colorbar;  cb.Label.String = 'kPa';
title(sprintf('max|p| whole run: %.0f kPa', pMaxAll/1e3));  xlabel('x [mm]');  ylabel('y [mm]');
exportgraphics(fg, fullfile(code, 'figures_logs', ['settle_2D_' tag '.png']), 'Resolution', 110);  close(fg);
% highest |p| anywhere in the water at every time step (as ..._peaktime_onerun.png)
fg = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 400]);
plot(t*1e3, snapMax/1e3, 'Color', [0.4 0.4 0.4]);  hold on;  grid on;
plot(t(itk)*1e3, pk/1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);  xlim([0 t(end)*1e3]);
xlabel('Time [ms]');  ylabel('max|p| in water [kPa]');
title(sprintf('2D %s: highest |p| anywhere in the water at each moment; absolute maximum %.0f kPa at t = %.4f ms', ...
    tags{NOLAYERS + 1}, pk/1e3, t(itk)*1e3));
print(fg, fullfile(code, 'figures_logs', ['settle_2D_' tag '_peaktime.png']), '-dpng', '-r130');  close(fg);
if NONLIN && SCALE == 1, compareLinear(code, linTag, tag, tB, A, H, Afoc, snapMax, pMaxAll, Pmap, t, iFoc, idx, x_vec, y_vec, Nx, Ny); end
fprintf('SETTLE 2D %s FINISHED OK %s\n', tag, char(datetime('now')));
end

function compareLinear(code, linTag, tag, tB, A, H, Afoc, snapMax, pMaxAll, Pmap, t, iFoc, idx, x_vec, y_vec, Nx, Ny)
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
% nonlinear vs linear run of the same case (same source, sensors and time steps)
L = load(fullfile(resDir, ['settle_2D_' linTag '.mat']), 'A', 'Afoc', 'snapMax', 'pMaxAll', 'Pmap', 'idx');
assert(isequal(L.idx, idx) && numel(L.snapMax) == numel(snapMax), 'linear run has other sensors / time steps');
rmsv = @(v) sqrt(mean(abs(v).^2));  nB = numel(tB);
blkMax = @(s) arrayfun(@(k) max(s(t >= tB(k) - tB(1) & t < tB(k))), 1:nB);   % tB = (1:nB)*Tb
bL = blkMax(L.snapMax);  bN = blkMax(snapMax);  last2 = tB > tB(end) - 2e-3;
[~, iFm] = max(abs(A(:, end)));   % sensor with the largest steady 40 kHz amplitude
[a, b] = ind2sub([Nx Ny], idx(iFm));
fprintf('\n===== NONLINEAR vs LINEAR (%s vs %s) =====\n', tag, linTag);
fprintf('whole-run max |p| in water:   linear %8.1f kPa, nonlinear %8.1f kPa, change %+.2f %%\n', ...
    L.pMaxAll/1e3, pMaxAll/1e3, 100*(pMaxAll/L.pMaxAll - 1));
fprintf('steady max |p| (block max, mean of the last 2 ms): linear %.1f, nonlinear %.1f kPa, change %+.2f %%\n', ...
    mean(bL(last2))/1e3, mean(bN(last2))/1e3, 100*(mean(bN(last2))/mean(bL(last2)) - 1));
fprintf('steady 40 kHz, last block: focus linear %.1f, nonlinear %.1f kPa (%+.2f %%); largest point (%.0f, %.0f) mm: %.1f vs %.1f kPa (%+.2f %%)\n', ...
    L.Afoc(end)/1e3, Afoc(end)/1e3, 100*(Afoc(end)/L.Afoc(end) - 1), x_vec(a)*1e3, y_vec(b)*1e3, ...
    abs(L.A(iFm, end))/1e3, abs(A(iFm, end))/1e3, 100*(abs(A(iFm, end))/abs(L.A(iFm, end)) - 1));
fprintf('40 kHz field difference (rms over sensors, last block): %.2f %%\n', 100*rmsv(A(:, end) - L.A(:, end))/rmsv(L.A(:, end)));
Pd = Pmap - L.Pmap;  fprintf('max|p| map difference (rms over water): %.2f %%\n', 100*rmsv(Pd(~isnan(Pd)))/rmsv(L.Pmap(~isnan(L.Pmap))));
fprintf('\nharmonics in %% of the local 40 kHz amplitude, per block (rubber/foam excluded):\n');
fprintf('block end [ms] | 80 kHz focus | 80 kHz at largest point | 80 kHz max over sensors [kPa] | 120 kHz max [kPa]\n');
for k = [4:4:nB nB]
    fprintf('%8.2f | %6.2f %% | %6.2f %% | %8.2f | %7.3f\n', tB(k)*1e3, 100*abs(H(iFoc, 2, k))/abs(H(iFoc, 1, k)), ...
        100*abs(H(iFm, 2, k))/abs(H(iFm, 1, k)), max(abs(H(:, 2, k)))/1e3, max(abs(H(:, 3, k)))/1e3);
end
h2 = abs(H(:, 2, end));  [m2, i2] = max(h2);  [a2, b2] = ind2sub([Nx Ny], idx(i2));
fprintf('steady (last block): largest 80 kHz %.2f kPa at (%.0f, %.0f) mm = %.2f %% of the largest 40 kHz amplitude\n', ...
    m2/1e3, x_vec(a2)*1e3, y_vec(b2)*1e3, 100*m2/max(abs(H(:, 1, end))));
fg = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 450]);
subplot(1, 2, 1);  plot(tB*1e3, bL/1e3, 'o-', tB*1e3, bN/1e3, 's-');  grid on;
xlabel('t [ms]');  ylabel('max |p| in water per 10 cycles [kPa]');  legend('linear', 'nonlinear', 'Location', 'best');
title(['2D ' strrep(linTag, '_', ' ') ': linear vs nonlinear']);
subplot(1, 2, 2);  plot(tB*1e3, 100*squeeze(abs(H(iFoc, 2, :)) ./ abs(H(iFoc, 1, :))), 'o-', ...
    tB*1e3, 100*squeeze(abs(H(iFm, 2, :)) ./ abs(H(iFm, 1, :))), 's-');  grid on;
xlabel('t [ms]');  ylabel('80 kHz / 40 kHz [%]');  legend('focus', 'largest 40 kHz point', 'Location', 'best');
exportgraphics(fg, fullfile(code, 'figures_logs', ['settle_2D_' tag '_vs_linear.png']), 'Resolution', 110);  close(fg);
end
