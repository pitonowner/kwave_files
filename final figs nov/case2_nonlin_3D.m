% case2_nonlin_3D.m
% 3D vessel WITHOUT rubber and foam (water, 1.7 mm steel wall, air), for the
% comparison of linear and nonlinear water with two solvers:
%   SOLVER = 'elastic'  pstdElastic3D_nonlin      (own: elastic steel + nonlinear water)
%   SOLVER = 'fluid'    kspaceFirstOrder3D_nlmask (k-Wave fluid solver; steel as a fluid)
%   NONLIN = false / true   water B/A = 4.96 (steel and air always linear)
% Geometry, source (whole wall thickness under the 8 transducers, one factor),
% grid (1 mm) and time step as in case2_elastic_311_rubfoam_3D.m. At 1 mm every
% material carries 40, 80 and 120 kHz (air limit 171 kHz).
%
% Amplitude: the LINEAR run uses AMP (default 0.02734) and scales the results with
% calScale = v0 / first-burst face velocity (exact for a linear model). The
% NONLINEAR run cannot be scaled afterwards: it reads AMP*calScale of the linear run
% of the same solver and T_END and uses that as its input (no scaling).
% -> run linear first.
%
% RUN_MODE: 'timing' (~150 steps, time per step), 'onerun' (to T_END).
% Inputs: SOLVER, NONLIN, T_END [s] (default 2e-3), RUN_MODE, AMP_IN
% Output: nl3D_<solver>_<linear|nonlinear>_T<ms>ms_{results,Pabs3D}.mat, figures, log

clearvars -except SOLVER NONLIN T_END RUN_MODE AMP_IN
if ~exist('SOLVER', 'var'),   SOLVER = 'elastic'; end
if ~exist('NONLIN', 'var'),   NONLIN = false; end
if ~exist('T_END', 'var'),    T_END = 2e-3; end
if ~exist('RUN_MODE', 'var'), RUN_MODE = 'timing'; end
isFluid = strcmp(SOLVER, 'fluid');
linStr = {'linear', 'nonlinear'};
tagOf = @(nl) sprintf('nl3D_%s_%s_T%gms_', SOLVER, linStr{nl + 1}, T_END*1e3);
tag = tagOf(NONLIN);
scriptDir = fileparts(mfilename('fullpath'));
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
figDir = fullfile(scriptDir, 'figures_logs');
FB_WIN = [2/40e3, 0.55e-3];
fprintf('SOLVER = %s, %s, T_END = %.3f ms, RUN_MODE = %s, tag %s\n', SOLVER, linStr{NONLIN + 1}, T_END*1e3, RUN_MODE, tag);

%% GEOMETRY (as case2_elastic_311_rubfoam_3D.m, no layers)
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

%% MEDIUM
cpW = 1480; rhoW = 1000; cpS = 5759; csS = 3134; rhoS = 7880; cpA = 343; rhoA = 12; BonA_water = 4.96;
cp = zeros(Nx, Ny, Nz, 'single');  rho = cp;
cp(water_mask) = cpW;  rho(water_mask) = rhoW;
cp(steel_mask) = cpS;  rho(steel_mask) = rhoS;
cp(air_mask)   = cpA;  rho(air_mask)   = rhoA;
medium.density = rho;  clear rho
if isFluid
    medium.sound_speed = cp;
    if NONLIN
        medium.BonA = zeros(Nx, Ny, Nz, 'single');  medium.BonA(water_mask) = BonA_water;   % 0 = linear node
    end
else
    medium.sound_speed_compression = cp;
    cs = zeros(Nx, Ny, Nz, 'single');  cs(steel_mask) = csS;  medium.sound_speed_shear = cs;  clear cs
    if NONLIN
        medium.BonA = nan(Nx, Ny, Nz, 'single');  medium.BonA(water_mask) = BonA_water;    % NaN = linear node
    end
end
clear cp

%% TIME
CFL = 0.15;
if strcmp(RUN_MODE, 'timing'), t_end = 150*CFL*dx/cpS; else, t_end = T_END; end
kgrid.makeTime(cpS, CFL, t_end);  t = kgrid.t_array;  Nt = numel(t);

%% SOURCE: whole wall thickness under the 55 mm discs, inward normal
angles = deg2rad(angleSpac*((1:numOfEl) - (numOfEl + 1)/2));
wallRing = (Rxy > Rin) & (Rxy <= Rout);
discs = false(Nx, Ny, Nz);  source.u_mask = false(Nx, Ny, Nz);  elOf = zeros(Nx, Ny, Nz, 'uint8');
for n = 1:numOfEl
    dTheta = atan2(sin(phiXY - angles(n)), cos(phiXY - angles(n)));
    inDisc = (Rout*dTheta).^2 + (Z3 - zSrc).^2 <= trRad^2;
    discs = discs | inDisc;
    pm = wallRing & inDisc & inZside;
    source.u_mask = source.u_mask | pm;  elOf(pm) = n;
end
src = find(source.u_mask);  [ixs, iys, izs] = ind2sub([Nx Ny Nz], src);
rS = hypot(x_vec(ixs), y_vec(iys));  nxS = -x_vec(ixs)./rS;  nyS = -y_vec(iys)./rS;  elSrc = double(elOf(src));
v0 = 2*pi*f0*4.3814e-7;
if NONLIN
    L = load(fullfile(resDir, [tagOf(false) 'results_onerun.mat']), 'AMP', 'calScale');
    AMP = L.AMP*L.calScale;
    fprintf('Input factor from the linear run: AMP = %.5f x %.5f = %.5f (results NOT scaled)\n', L.AMP, L.calScale, AMP);
else
    AMP = 0.02734;  if exist('AMP_IN', 'var'), AMP = AMP_IN; end
    fprintf('Input factor AMP = %.5f (results scaled with calScale)\n', AMP);
end
sig = single(v0*sin(2*pi*f0*t));
source.u_mode = 'additive';
% both solvers: per-voxel amplitudes x one signal (u_sig); a full Nsrc x Nt matrix
% (31380 x 115182) exceeds the 2^31-element limit of one GPU array
source.ux = single(AMP*nxS);  source.uy = single(AMP*nyS);  source.u_sig = sig;

%% SENSORS: focus, wall velocity, water 5 mm inside, steady-state grid, axis lines
[~, ixf] = min(abs(x_vec));  [~, iyf] = min(abs(y_vec));  [~, izf] = min(abs(z_vec - zSrc));
zLev = izf + (-1:1)*round(8e-3/dx);             % 3 heights (GPU memory of the recorded series)
srcSel = ismember(izs, zLev);  srcSub = src(srcSel);  elSub = elSrc(srcSel);  nxSub = nxS(srcSel);  nySub = nyS(srcSel);
inLev = false(1, 1, Nz);  inLev(zLev) = true;
watIdx = find(discs & water_mask & Rxy > Rin - 6e-3 & Rxy <= Rin - 5e-3 & inLev);  clear discs
[a1, b1, ~] = ind2sub([Nx Ny Nz], watIdx);
[~, elWat] = min(abs(atan2(y_vec(b1), x_vec(a1)) - angles), [], 2);
nxW = -x_vec(a1)./hypot(x_vec(a1), y_vec(b1));  nyW = -y_vec(b1)./hypot(x_vec(a1), y_vec(b1));
nStep = round(35e-3/dx);  mon = false(Nx, Ny, Nz);
mon(mod(ixf-1, nStep)+1:nStep:end, mod(iyf-1, nStep)+1:nStep:end, mod(izf-1, nStep)+1:nStep:end) = true;
monIdx = find(mon & water_mask);  clear mon
ax = false(Nx, Ny, Nz);  zAx = find(z_vec > zB + 5e-3 & z_vec < zT - 5e-3);  zAx = zAx(1:5:end);   % every 5 mm
ax(abs(x_vec) <= 20e-3, iyf, zAx) = true;  ax(ixf, abs(y_vec) <= 20e-3, zAx) = true;   % near the axis
axIdx = find(ax & water_mask);  clear ax
sensor.mask = false(Nx, Ny, Nz);  sensor.mask([ixf + (iyf-1)*Nx + (izf-1)*Nx*Ny; srcSub; watIdx; monIdx; axIdx]) = true;
sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
if ~isFluid, sensor.snap_mask = water_mask; end
sIdx = find(sensor.mask);
fprintf('Grid %d x %d x %d, dt %.3f ns, %d steps; source %d voxels; sensors %d (axis lines %d)\n', ...
    Nx, Ny, Nz, kgrid.dt*1e9, Nt, numel(src), numel(sIdx), numel(axIdx));

%% SIMULATION
args = {'PlotSim', false, 'DataCast', 'gpuArray-single', 'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2};
tic;
if isFluid
    sd = kspaceFirstOrder3D_nlmask(kgrid, medium, source, sensor, args{:});
else
    sd = pstdElastic3D_nonlin(kgrid, medium, source, sensor, args{:});
end
tSim = toc;  clear source medium
fprintf('Simulation time: %.1f min (%.3f s per step)\n', tSim/60, tSim/Nt);
f = fieldnames(sd);
for k = 1:numel(f)
    sd.(f{k}) = gather(sd.(f{k}));
    if any(~isfinite(sd.(f{k})(:))), error('Simulation unstable: %s contains NaN/Inf.', f{k}); end
end
if strcmp(RUN_MODE, 'timing')
    NtFull = ceil(T_END/kgrid.dt);
    fprintf('TIMING: %.3f s per step -> T_END = %.2f ms (%d steps) ~ %.1f h\n', tSim/Nt, T_END*1e3, NtFull, tSim/Nt*NtFull/3600);
    return
end

%% FACE VELOCITY (first burst), scaling
T0 = 1/f0;  nC = floor(t(end)/T0 + 1e-6);  tc = ((1:nC) - 0.5)*T0;
rowOf = @(idx) arrayfun(@(i) find(sIdx == i, 1), idx);
[~, subRows] = ismember(srcSub, sIdx);  [~, watRows] = ismember(watIdx, sIdx);
[~, monRows] = ismember(monIdx, sIdx);  [~, axRows] = ismember(axIdx, sIdx);
focusRow = rowOf(ixf + (iyf-1)*Nx + (izf-1)*Nx*Ny);
un = double(sd.ux(subRows, :)).*nxSub + double(sd.uy(subRows, :)).*nySub;
Aun = cycAmp(un, t, f0, nC);  clear un
selFB = tc >= FB_WIN(1) & tc <= FB_WIN(2);
Afb = mean(Aun(:, selFB), 'all');  calScale = v0/Afb;
if NONLIN, sc = 1; else, sc = calScale; end
Ael = accumarray(elSub, mean(Aun(:, selFB), 2), [numOfEl 1], @mean);
fprintf('First-burst face velocity %.5f m/s = %.4f x target (calScale %.5f)%s\n', Afb, Afb/v0, calScale, ...
    repmat(' -> linear run: results scaled', 1, ~NONLIN));
unW = double(sd.ux(watRows, :)).*nxW + double(sd.uy(watRows, :)).*nyW;
Awat = accumarray(elWat, mean(cycAmp(unW, t, f0, nC), 2), [numOfEl 1], @mean)*sc;  clear unW
fprintf('  velocity / v0 per transducer, wall: %s | water 5 mm inside: %s | mirrored mismatch in water %.1f %%\n', ...
    mat2str(sc*Ael'/v0, 3), mat2str(Awat'/v0, 3), 100*max(abs(Awat(1:4)./Awat(8:-1:5) - 1)));

%% PRESSURE: maps, maximum, steady state, harmonics
Pabs = sc*max(abs(sd.p_max_all), abs(sd.p_min_all));  PmaxAll = sc*sd.p_max_all;  PminAll = sc*sd.p_min_all;
Pw = Pabs;  Pw(~water_mask) = 0;  [pMax, iM] = max(Pw(:));  [ixm, iym, izm] = ind2sub([Nx Ny Nz], iM);  clear Pw
fprintf('Max |p| in water %.2f kPa at (%.1f, %.1f, %.1f) mm; highest / lowest %+.2f / %+.2f kPa\n', pMax/1e3, ...
    x_vec(ixm)*1e3, y_vec(iym)*1e3, z_vec(izm)*1e3, max(PmaxAll(water_mask))/1e3, min(PminAll(water_mask))/1e3);
pFocus = sc*double(sd.p(focusRow, :));
pAx = sc*double(sd.p(axRows, :));
[~, iNear] = min((x_vec(mod(axIdx-1, Nx)+1) - x_vec(ixm)).^2 + ...
    (y_vec(mod(floor((axIdx-1)/Nx), Ny)+1) - y_vec(iym)).^2 + (z_vec(floor((axIdx-1)/(Nx*Ny))+1) - z_vec(izm)).^2);
pNear = pAx(iNear, :);  posNear = [x_vec(mod(axIdx(iNear)-1, Nx)+1), y_vec(mod(floor((axIdx(iNear)-1)/Nx), Ny)+1), ...
    z_vec(floor((axIdx(iNear)-1)/(Nx*Ny))+1)];
last = t > t(end) - 10/f0;
Hf = harmonics(pFocus(last), t(last), f0, 3);  Hn = harmonics(pNear(last), t(last), f0, 3);
Hax = harmonics(pAx(:, last), t(last), f0, 3);          % 3 x axis points, complex
fprintf('Harmonics 40/80/120 kHz, last 10 cycles [kPa]: focus %s | point nearest the max (%.1f, %.1f, %.1f) mm %s\n', ...
    mat2str(abs(Hf')/1e3, 4), posNear*1e3, mat2str(abs(Hn')/1e3, 4));
Amon = zeros(numel(monIdx), nC);  pMon = sc*double(sd.p(monRows, :));
for k = 1:nC
    q = t >= (k-1)*T0 & t < k*T0;  M = [cos(2*pi*f0*t(q)'), sin(2*pi*f0*t(q)'), ones(nnz(q), 1)];
    cf = M \ pMon(:, q).';  Amon(:, k) = (cf(1, :) - 1i*cf(2, :)).';
end
clear pMon
devPrev = nan(1, nC);  devPrev(11:end) = vecnorm(Amon(:, 11:end) - Amon(:, 1:end-10))./vecnorm(Amon(:, 11:end));
envF = abs(cycAmp(pFocus, t, f0, nC));
fprintf('Steady state: field change vs 10 cycles earlier at the end %.1f %%; focus amplitude last 10 cycles %.1f kPa\n', ...
    100*mean(devPrev(end-9:end)), mean(envF(end-9:end))/1e3);
if ~isFluid
    pSnapMax = sc*double(max(sd.snap_max_abs));
    fprintf('Check: highest |p| in water from the per-step record %.2f kPa (map %.2f kPa)\n', pSnapMax/1e3, pMax/1e3);
end
clear sd

%% SAVE + FIGURE
Pxy = Pabs(:, :, izm);  Pxz = squeeze(Pabs(:, iyf, :));
save(fullfile(resDir, [tag 'results_onerun.mat']), 'SOLVER', 'NONLIN', 'T_END', 'AMP', 'calScale', 'sc', 'Afb', 'v0', ...
    'Ael', 'Awat', 'pMax', 'ixm', 'iym', 'izm', 'x_vec', 'y_vec', 'z_vec', 'Pxy', 'Pxz', 'pFocus', 'pNear', 'posNear', ...
    't', 'Hf', 'Hn', 'Hax', 'axIdx', 'Amon', 'devPrev', 'envF', 'tc', 'tSim', '-v7.3');
save(fullfile(resDir, [tag 'Pabs3D_onerun.mat']), 'Pabs', 'PmaxAll', 'PminAll', 'water_mask', 'x_vec', 'y_vec', 'z_vec', '-v7.3');
fig = figure('Color', 'w', 'Position', [50 50 1500 600], 'Visible', 'off');
A = double(Pxy)/1e3;  A(~water_mask(:, :, izm)) = nan;
subplot(1, 2, 1);  imagesc(x_vec*1e3, y_vec*1e3, A', 'AlphaData', ~isnan(A'));  axis image;  set(gca, 'YDir', 'normal');
colorbar;  title(sprintf('%s %s: max|p| [kPa], XY at z = %.1f mm', SOLVER, linStr{NONLIN+1}, z_vec(izm)*1e3));
A = double(Pxz)/1e3;  A(~squeeze(water_mask(:, iyf, :))) = nan;
subplot(1, 2, 2);  imagesc(x_vec*1e3, z_vec*1e3, A', 'AlphaData', ~isnan(A'));  axis image;  set(gca, 'YDir', 'normal');
colorbar;  title('max|p| [kPa], XZ at y = 0');
print(fig, fullfile(figDir, [tag 'pmax.png']), '-dpng', '-r130');
fprintf('Saved %s\nRUN FINISHED OK\n', fullfile(resDir, [tag 'results_onerun.mat']));

%% ---------------- local functions ----------------
function A = cycAmp(s, t, f0, nC)
% 40 kHz amplitude of every row of s in every cycle
A = zeros(size(s, 1), nC);  T0 = 1/f0;
for k = 1:nC
    q = t >= (k-1)*T0 & t < k*T0;
    M = [cos(2*pi*f0*t(q)'), sin(2*pi*f0*t(q)'), ones(nnz(q), 1)];
    c = M \ s(:, q).';  A(:, k) = hypot(c(1, :), c(2, :)).';
end
end

function H = harmonics(s, tt, f0, nH)
% complex amplitudes at f0 ... nH*f0 of every row of s (p = Re(H e^{i n w t}))
M = ones(numel(tt), 1);
for n = 1:nH, M = [M, cos(2*pi*n*f0*tt(:)), sin(2*pi*n*f0*tt(:))]; end %#ok<AGROW>
C = M \ s.';
H = C(2:2:end, :) - 1i*C(3:2:end, :);
end
