% case2_2D_nonlinear.m
% 2D vessel model with NONLINEAR water, two solver options. Geometry, materials,
% source, time step and target face velocity are the same as in
% case2_elastic_311_rubfoam_v3_air.m (dx = 0.5 mm, 3 ms, air rho = 12).
%
%   SOLVER = 'fluid'    option A: kspaceFirstOrder2D_nlmask. k-Wave's own nonlinear
%                       solver; every material is a fluid, so the steel wall has
%                       no shear / bending waves.
%   SOLVER = 'elastic'  option B: pstdElastic2D_nonlin. The elastic solver of the
%                       linear script with lambda -> lambda + (2 + B/A)*p in water;
%                       the steel stays elastic.
%   NONLIN = true / false   water with B/A = 4.96 / linear. Rubber, foam, steel and
%                       air are always linear.
%   RUN_MODE = 'calibrate'  'fluid' only: 0.575 ms linear run, saves the input factor
%                       AMP that gives first-burst face velocity v0. Run it first.
%                       'elastic' uses rubfoam_v3air_rho12_calibration.mat.
%              'onerun'     full 3 ms run
%              'compare'    no simulation: figures + table of the 4 saved onerun files
%
% Both solvers (copies in modified_kwave_solvers\) must be in the k-Wave folder.
% Not modelled: cavitation. Large negative pressures in water would in reality
% create bubbles, which neither option includes.
%
% Example:  SOLVER = 'elastic'; NONLIN = true; RUN_MODE = 'onerun'; case2_2D_nonlinear

clearvars -except SOLVER NONLIN RUN_MODE
if ~exist('SOLVER', 'var'),   SOLVER = 'elastic'; end
if ~exist('NONLIN', 'var'),   NONLIN = true; end
if ~exist('RUN_MODE', 'var'), RUN_MODE = 'onerun'; end
scriptDir = fileparts(mfilename('fullpath'));
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
figDir = fullfile(scriptDir, 'figures_logs');
if strcmp(RUN_MODE, 'compare'), compareRuns(scriptDir, figDir); return, end
isFluid = strcmp(SOLVER, 'fluid');
if strcmp(RUN_MODE, 'calibrate')
    if ~isFluid, error('calibrate is for SOLVER = ''fluid'' only.'); end
    NONLIN = false;
end
linStr = {'linear', 'nonlinear'};
fprintf('SOLVER = %s, %s, RUN_MODE = %s\n', SOLVER, linStr{NONLIN + 1}, RUN_MODE);

%% GRID
dx = 0.5e-3;
Nx = round(0.52/dx);
while max(factor(Nx + 40)) > 7, Nx = Nx + 1; end
Ny = Nx;
kgrid = kWaveGrid(Nx, dx, Ny, dx);
x_vec = kgrid.x_vec(:);  y_vec = kgrid.y_vec(:);
[X, Y] = ndgrid(x_vec, y_vec);
R = hypot(X, Y);

%% GEOMETRY
f0 = 40e3;  numOfEl = 8;  angleSpac = 18;  trDiam = 0.055;
R_in = 0.225;  wallThi = 0.0017;  Rout = R_in + wallThi;
water_mask = R <= R_in;                      % inside the vessel (water + layers)
steel_mask = R <= Rout & ~water_mask;
air_mask   = R > Rout;
R1 = R_in - 4e-3;  R2 = R1 - 13e-3;          % rubber 4 mm, foam 13 mm
dphi  = angle(exp(1i*(atan2(Y, X) - pi)));
inArc = abs(dphi) <= deg2rad(97);
tol = 1e-6*dx;
rub_mask  = R >= R1 - tol & inArc & water_mask;
foam_mask = R >= R2 - tol & R < R1 - tol & inArc & water_mask;
waterOnly_mask = water_mask & ~rub_mask & ~foam_mask;

%% MEDIUM
cp = 1480*ones(Nx, Ny);  cs = zeros(Nx, Ny);  rho = 1000*ones(Nx, Ny);  al = zeros(Nx, Ny);
cp(steel_mask) = 5759;  cs(steel_mask) = 3134;  rho(steel_mask) = 7880;
cp(air_mask)   = 343;   rho(air_mask)  = 12;
alphaOf = @(eta, c) 20*log10(exp(1))*(2*pi*f0*eta/(2*c))/100/(f0/1e6)^2;   % dB/(MHz^2 cm)
cp(rub_mask)  = 1250;  rho(rub_mask)  = 1435.8;  al(rub_mask)  = alphaOf(0.2, 1250);
cp(foam_mask) = 60;    rho(foam_mask) = 93.04;   al(foam_mask) = alphaOf(0.1, 60);
BonA_water = 4.96;                           % water, about 20 degC
medium.density = rho;
if isFluid
    medium.sound_speed = cp;
    medium.alpha_coeff = al;  medium.alpha_power = 2;  medium.alpha_mode = 'stokes';
    medium.BonA = zeros(Nx, Ny);             % 0 = linear node in the patched solver
    if NONLIN, medium.BonA(waterOnly_mask) = BonA_water; end
else
    medium.sound_speed_compression = cp;  medium.sound_speed_shear = cs;
    medium.alpha_coeff_compression = al;  medium.alpha_coeff_shear = zeros(Nx, Ny);
    medium.BonA = nan(Nx, Ny);               % NaN = linear node in the patched solver
    if NONLIN, medium.BonA(waterOnly_mask) = BonA_water; end
end

%% TIME
FB_WIN = [2/f0, 0.55e-3];                    % first burst, before the first echo is back
t_end = 3e-3;
if strcmp(RUN_MODE, 'calibrate'), t_end = FB_WIN(2) + 1/f0; end
kgrid.makeTime(5759, 0.15, t_end);
t = kgrid.t_array;  Nt = numel(t);

%% SOURCE
angles = deg2rad(angleSpac*((1:numOfEl) - (numOfEl + 1)/2));
source.u_mask = false(Nx, Ny);
for n = 1:numOfEl
    dTheta = angle(exp(1i*(atan2(Y, X) - angles(n))));
    source.u_mask = source.u_mask | (steel_mask & R >= Rout - 1e-3 & abs(Rout*dTheta) <= trDiam/2);
end
v0 = 2*pi*f0*4.3814e-7;                      % target face velocity, 0.1101 m/s
fluidCal = fullfile(resDir, 'nonlin2D_fluid_calibration.mat');
if strcmp(RUN_MODE, 'calibrate')
    AMP = 1;
elseif isFluid
    C = load(fluidCal);  AMP = C.calFB;
else
    C = load(fullfile(resDir, 'rubfoam_v3air_rho12_calibration.mat'));  AMP = C.calFB;
end
src = find(source.u_mask);
nxS = -X(src)./R(src);  nyS = -Y(src)./R(src);
sig = single(AMP*v0*sin(2*pi*f0*t));
source.u_mode = 'additive';
source.ux = single(nxS)*sig;  source.uy = single(nyS)*sig;

%% SENSOR: focus, point of the linear maximum (-11.0, 0.5) mm, every 10th source pixel
[~, i0] = min(abs(x_vec));  [~, j0] = min(abs(y_vec));
[~, i1] = min(abs(x_vec + 11e-3));  [~, j1] = min(abs(y_vec - 0.5e-3));
ptIdx = [sub2ind([Nx Ny], i0, j0), sub2ind([Nx Ny], i1, j1)];
sub = src(1:10:end);
sensor.mask = false(Nx, Ny);  sensor.mask([ptIdx(:); sub]) = true;
sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
sIdx = find(sensor.mask);
[~, ptRow] = ismember(ptIdx, sIdx);  [~, subRow] = ismember(sub, sIdx);

%% SIMULATION
fprintf('Grid %d x %d, dt %.3f ns, %d steps, %d source pixels, AMP %.5f\n', Nx, Ny, kgrid.dt*1e9, Nt, numel(src), AMP);
try, g = gpuDevice; castType = 'gpuArray-single'; fprintf('GPU: %s\n', g.Name);
catch, castType = 'single'; end
args = {'PlotSim', false, 'DataCast', castType, 'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2};
tic;
if isFluid
    sd = kspaceFirstOrder2D_nlmask(kgrid, medium, source, sensor, args{:});
else
    sd = pstdElastic2D_nonlin(kgrid, medium, source, sensor, args{:});
end
fprintf('Simulation time: %.1f min\n', toc/60);
sd = structfun(@gather, sd, 'UniformOutput', false);
if any(~isfinite(sd.p(:))) || any(~isfinite(sd.p_max_all(:)))
    error('Simulation unstable: NaN/Inf in the pressure.');
end

%% FACE VELOCITY, first burst (same definition as the linear script)
un = double(sd.ux(subRow, :)).*nxS(1:10:end) + double(sd.uy(subRow, :)).*nyS(1:10:end);
kc = find(((1:floor(t(end)*f0)) - 0.5)/f0 >= FB_WIN(1) & ((1:floor(t(end)*f0)) - 0.5)/f0 <= FB_WIN(2));
A = zeros(numel(sub), numel(kc));
for k = 1:numel(kc)
    q = t >= (kc(k) - 1)/f0 & t < kc(k)/f0;
    H = harmonics(un(:, q), t(q), f0, 1);  A(:, k) = H.';
end
Afb = mean(A(:));
fprintf('First-burst face velocity: %.5f m/s = %.3f x target\n', Afb, Afb/v0);
if strcmp(RUN_MODE, 'calibrate')
    calFB = AMP*v0/Afb;
    save(fluidCal, 'calFB', 'Afb', 'v0', 'dx', 'FB_WIN');
    fprintf('CALIBRATION (fluid): AMP = %.5f saved to %s\n', calFB, fluidCal);
    return
end

%% RESULTS
p_pts = double(sd.p(ptRow, :));              % rows: focus, point of the linear maximum
PmaxAll = double(sd.p_max_all);  PminAll = double(sd.p_min_all);
Pw = max(abs(PmaxAll), abs(PminAll));  Pw(~waterOnly_mask) = nan;
[pMax, iM] = max(Pw(:));  [ixm, iym] = ind2sub([Nx Ny], iM);
last10 = t > t(end) - 10/f0;
H = harmonics(p_pts(:, last10), t(last10), f0, 5);      % 5 x 2
fprintf('Max |p| in water: %.2f kPa at x = %.1f, y = %.1f mm\n', pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3);
fprintf('Highest / lowest pressure in water: %+.2f / %+.2f kPa\n', ...
    max(PmaxAll(waterOnly_mask))/1e3, min(PminAll(waterOnly_mask))/1e3);
% note: includes the effect of the changing echo amplitude, see compareRuns
fprintf('Harmonics 1-5, last 10 cycles [kPa]: focus %s | (-11.0, 0.5) mm %s\n', ...
    mat2str(H(:, 1)'/1e3, 4), mat2str(H(:, 2)'/1e3, 4));
outFile = fullfile(resDir, sprintf('nonlin2D_%s_%s.mat', SOLVER, linStr{NONLIN + 1}));
p_pts = single(p_pts);  PmaxAll = single(PmaxAll);  PminAll = single(PminAll);
save(outFile, 'p_pts', 't', 'PmaxAll', 'PminAll', 'pMax', 'ixm', 'iym', 'H', 'Afb', 'v0', 'AMP', ...
    'BonA_water', 'SOLVER', 'NONLIN', 'x_vec', 'y_vec', 'waterOnly_mask', '-v7.3');
fprintf('Saved %s\nRUN FINISHED OK\n', outFile);

%% ---------------- local functions ----------------
function H = harmonics(s, tt, f0, nH)
% amplitudes at f0, 2*f0 ... nH*f0 of every row of s (least squares, with offset)
M = ones(numel(tt), 1);
for n = 1:nH, M = [M, cos(2*pi*n*f0*tt(:)), sin(2*pi*n*f0*tt(:))]; end %#ok<AGROW>
C = M \ s.';
H = hypot(C(2:2:end, :), C(3:2:end, :));
end

function compareRuns(scriptDir, figDir)
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
sv = {'fluid', 'elastic'};  ln = {'linear', 'nonlinear'};
ttl = {'Option A: fluid solver (steel as fluid)', 'Option B: elastic solver (patched)'};
for s = 2:-1:1
    for k = 2:-1:1, D(s, k) = load(fullfile(resDir, sprintf('nonlin2D_%s_%s.mat', sv{s}, ln{k}))); end
end
for s = 1:2
    for k = 1:2
        d = D(s, k);  w = d.waterOnly_mask;
        fprintf('%-8s %-10s max|p| %8.2f kPa at (%6.1f, %6.1f) mm | max %+9.2f | min %+9.2f kPa | face v %.3f x target\n', ...
            sv{s}, ln{k}, d.pMax/1e3, d.x_vec(d.ixm)*1e3, d.y_vec(d.iym)*1e3, ...
            max(d.PmaxAll(w))/1e3, min(d.PminAll(w))/1e3, d.Afb/d.v0);
    end
    a = max(abs(D(s,1).PmaxAll), abs(D(s,1).PminAll));  b = max(abs(D(s,2).PmaxAll), abs(D(s,2).PminAll));
    w = D(s,1).waterOnly_mask;
    fprintf('%-8s map difference nonlinear - linear in water: rms %.2f %% of the rms linear map, largest %.1f kPa\n', ...
        sv{s}, 100*rms(b(w) - a(w))/rms(a(w)), max(abs(b(w) - a(w)))/1e3);
end
% maps
fig = figure('Color', 'w', 'Position', [50 50 1500 900]);
for s = 1:2
    M = cell(1, 2);
    for k = 1:2
        M{k} = double(max(abs(D(s,k).PmaxAll), abs(D(s,k).PminAll)))/1e3;
        M{k}(~D(s,k).waterOnly_mask) = nan;
    end
    cm = max([M{1}(:); M{2}(:)]);
    dm = M{2} - M{1};
    for k = 1:3
        ax = subplot(2, 3, 3*(s - 1) + k);
        if k < 3, Z = M{k}; else, Z = dm; end
        x = D(s,1).x_vec*1e3;
        imagesc(x, x, Z', 'AlphaData', ~isnan(Z'));
        set(ax, 'YDir', 'normal', 'Color', [0.75 0.75 0.75]); axis image; hold on;
        th = linspace(0, 2*pi, 721);  plot(225.85*cos(th), 225.85*sin(th), 'k--');
        cb = colorbar; title(cb, 'kPa'); xlabel('x [mm]'); ylabel('y [mm]');
        if k < 3
            colormap(ax, parula); clim([0 cm]); title({ttl{s}, ['maximum |p|, ' ln{k}]});
        else
            up = linspace(0, 1, 128)';
            colormap(ax, [up up ones(128,1); ones(128,1) flipud(up) flipud(up)]);
            clim([-1 1]*max(abs(dm(:)))); title({ttl{s}, 'nonlinear minus linear'});
        end
    end
end
print(fig, fullfile(figDir, 'nonlin2D_pmax_compare.png'), '-dpng', '-r150');
% Harmonics created by the nonlinearity = harmonics of (nonlinear - linear).
% Fitting the runs directly is misleading: the echoes change the amplitude inside
% the window, so even the linear runs show apparent harmonics of a few percent.
HD = zeros(5, 2, 2);
pn = {'focus', '(-11.0, 0.5) mm'};
for s = 1:2
    t = D(s,1).t;  q = t > t(end) - 10/40e3;
    dp = double(D(s,2).p_pts) - double(D(s,1).p_pts);
    HD(:, :, s) = harmonics(dp(:, q), t(q), 40e3, 5);
    for j = 1:2
        fprintf('%-8s %-16s largest |nonlinear - linear| over the run %.2f kPa; difference at 40/80/120/160/200 kHz, last 10 cycles: %s %% of the 40 kHz amplitude (%.0f kPa)\n', ...
            sv{s}, pn{j}, max(abs(dp(j, :)))/1e3, mat2str(round(100*HD(:, j, s)'/D(s,1).H(1, j), 3)), D(s,1).H(1, j)/1e3);
    end
end
% waveform + harmonics at the focusfig = figure('Color', 'w', 'Position', [50 50 1400 800]);
for s = 1:2
    subplot(2, 2, 2*s - 1);
    t = D(s,1).t;  q = t > t(end) - 3/40e3;
    plot(t(q)*1e3, D(s,1).p_pts(1, q)/1e3, 'k-', 'LineWidth', 1.2); hold on; grid on;
    plot(t(q)*1e3, D(s,2).p_pts(1, q)/1e3, 'r--', 'LineWidth', 1.2);
    xlabel('Time [ms]'); ylabel('p [kPa]'); legend(ln, 'Location', 'best');
    title({ttl{s}, 'pressure at the focus, last 3 cycles'});
    subplot(2, 2, 2*s);
    bar(40*(1:5), 100*[HD(:,1,s)/D(s,1).H(1,1), HD(:,2,s)/D(s,1).H(1,2)]);
    grid on; xlabel('Frequency [kHz]'); ylabel('Amplitude [% of 40 kHz at that point]');
    legend({'focus', 'point of the maximum (-11.0, 0.5) mm'});
    title('Change caused by the nonlinearity (nonlinear minus linear), last 10 cycles');
end
print(fig, fullfile(figDir, 'nonlin2D_focus_harmonics.png'), '-dpng', '-r150');
end
