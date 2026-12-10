% case2_elastic_311_rubfoam_3D.m
% 3D version of case2_elastic_311_rubfoam_v3_air.m (geometry of case2_3D.m):
%   - cylindrical 304-steel pot, inner diameter 450 mm, water height 280 mm,
%     wall and bottom plate 1.7 mm, water filled to the top (free surface)
%   - 8 transducers (55 mm discs) on the OUTER side wall, 18 deg apart, centre
%     110 mm above the bottom; additive velocity source along the inward normal
%     in a 1 mm layer of the outer wall (same source model as the 2D v3 script)
%   - 4 mm EPDM rubber + 13 mm foam inside the wall on the arc opposite the
%     array (+-97 deg), over the full water height (not on the bottom)
%   - air outside the pot and above the water (c = 343 m/s, rho = AIR_RHO,
%     default 12: rho 1.2 is unstable at the steel/air interface in 2D)
%   - CFL 0.15 (Kelvin-Voigt absorption of the rubber is unstable at 0.3)
%   - results post-scaled so that the FIRST-BURST normal face velocity
%     (2/f0 ... 0.55 ms, before the first echo returns) equals v0 = 0.1101 m/s
%     (linear model: same as pre-scaling the input, see 2D chain test)
%
% Grid: the 2D tests want dx <= 0.25 mm for the 1.7 mm wall, but in 3D that is
% ~4.7e9 points (~1.4 TB). pstdElastic3D needs ~300 bytes per grid point
% (single, Kelvin-Voigt), so with the 96 GB GPU dx >= ~0.75 mm. Default DX = 1 mm
% (wall ~1.7 cells: the 2D dx = 1 mm run shows the error of this grid).
%
% RUN_MODE (set before calling; survives the clear below):
%   'geometry' - build the model, checks, memory estimate, plots. No simulation.
%   'timing'   - ~150 time steps, prints the time per step and the extrapolated
%                run time for T_END
%   'onerun'   - full run to T_END: focus p and u, face velocity, max |p| over the
%                whole run in the whole grid; global water peak, XY slice at the
%                peak z (+ XZ / YZ slices)
% Other inputs: DX [m] (default 1e-3), AIR_RHO (default 12), T_END [s] (default 1.2e-3)
%   e.g.  DX = 1e-3; T_END = 1.2e-3; RUN_MODE = 'onerun'; case2_elastic_311_rubfoam_3D

clearvars -except RUN_MODE AIR_RHO DX T_END CFL_IN
if ~exist('RUN_MODE', 'var') || isempty(RUN_MODE), RUN_MODE = 'geometry'; end
if ~exist('AIR_RHO', 'var') || isempty(AIR_RHO), AIR_RHO = 12; end
if ~exist('DX', 'var') || isempty(DX), DX = 1e-3; end
if ~exist('T_END', 'var') || isempty(T_END), T_END = 1.2e-3; end
outTag = sprintf('rubfoam3D_rho%g_dx%g_', AIR_RHO, DX*1e3);
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');
if ~exist(figDir, 'dir'), mkdir(figDir); end
FB_WIN = [2/40e3, 0.55e-3];                     % first burst [s]
fprintf('RUN_MODE = %s, DX = %.3f mm, AIR_RHO = %g, T_END = %.3f ms, tag %s\n', ...
    RUN_MODE, DX*1e3, AIR_RHO, T_END*1e3, outTag);

%% POT / TRANSDUCER PARAMETERS
f0 = 40000;  numOfEl = 8;  angleSpac = 18;  trDiam = 0.055;  trRad = trDiam/2;
potDiam = 0.45;  potHeight = 0.28;  trHeight = 0.11;   % transducer centre above the inner bottom
wallThi = 0.0017;
Rin  = potDiam/2;  Rout = Rin + wallThi;
zB = -potHeight/2;  zT = potHeight/2;                  % inner bottom / water surface [m]
zSrc = zB + trHeight;                                  % transducer centre height [m]
airMargin = 4e-3;                                      % air between pot and PML [m]

%% GRID (PML outside; Nx + 40 etc. with prime factors <= 7)
dx = DX;
Nx = ceil((2*Rout + 2*airMargin)/dx);
while max(factor(Nx + 40)) > 7, Nx = Nx + 1; end
Ny = Nx;
Nz = ceil((potHeight + wallThi + 2*airMargin)/dx);
while max(factor(Nz + 40)) > 7, Nz = Nz + 1; end
kgrid = kWaveGrid(Nx, dx, Ny, dx, Nz, dx);
x_vec = kgrid.x_vec(:);  y_vec = kgrid.y_vec(:);
zMid  = (zB - wallThi + zT)/2;                          % grid centre in pot coordinates
z_vec = kgrid.z_vec(:) + zMid;                          % pot coordinates [m]
Z3 = reshape(z_vec, 1, 1, Nz);

%% MASKS
[Xxy, Yxy] = ndgrid(x_vec, y_vec);
Rxy = hypot(Xxy, Yxy);
inZwater = Z3 > zB & Z3 <= zT;
inZbot   = Z3 > zB - wallThi & Z3 <= zB;
inZside  = Z3 > zB - wallThi & Z3 <= zT;
water_mask = (Rxy <= Rin) & inZwater;
steel_mask = ((Rxy > Rin) & (Rxy <= Rout) & inZside) | ((Rxy <= Rout) & inZbot);
air_mask   = ~water_mask & ~steel_mask;

%% LAYERS (rubber + foam, arc opposite the array, full water height)
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);
t_foam = 13e-3;  rho_foam = 93.04;  c_foam = 60;   eta_foam = 0.1;
alpha_foam = 20*log10(exp(1))*(2*pi*f0*eta_foam/(2*c_foam))/100/(f0/1e6)^2;
t_rub  = 4e-3;   rho_rub  = 1435.8; c_rub  = 1250; eta_rub  = 0.2;
alpha_rub  = 20*log10(exp(1))*(2*pi*f0*eta_rub/(2*c_rub))/100/(f0/1e6)^2;
phi_arr = mean(angles_deg);  halfWidth = 97;
R1 = Rin - t_rub;  R2 = R1 - t_foam;
phiXY = atan2(Yxy, Xxy);
dphi  = angle(exp(1i*(phiXY - deg2rad(phi_arr + 180))));
inArc = abs(dphi) <= deg2rad(halfWidth);
tol = 1e-6*dx;
rub_mask  = (Rxy >= R1 - tol) & inArc & water_mask;
foam_mask = (Rxy >= R2 - tol) & (Rxy < R1 - tol) & inArc & water_mask;
waterOnly_mask = water_mask & ~rub_mask & ~foam_mask;

%% MEDIUM (single to save memory)
cpW = 1480; rhoW = 1000; cpS = 5759; csS = 3134; rhoS = 7880; cpA = 343;
cp  = zeros(Nx, Ny, Nz, 'single');  cs = cp;  rho = cp;  aC = cp;
cp(water_mask) = cpW;   rho(water_mask) = rhoW;
cp(steel_mask) = cpS;   cs(steel_mask) = csS;  rho(steel_mask) = rhoS;
cp(air_mask)   = cpA;   rho(air_mask) = AIR_RHO;
cp(rub_mask)   = c_rub;  rho(rub_mask)  = rho_rub;  aC(rub_mask)  = alpha_rub;
cp(foam_mask)  = c_foam; rho(foam_mask) = rho_foam; aC(foam_mask) = alpha_foam;
medium.sound_speed_compression = cp;
medium.sound_speed_shear       = cs;
medium.density                 = rho;
medium.alpha_coeff_compression = aC;
medium.alpha_coeff_shear       = zeros(Nx, Ny, Nz, 'single');
clear cp cs rho aC

%% TIME
% CFL: the Kelvin-Voigt absorption (rubber, foam) is unstable at CFL 0.15 with
% dx = 0.25 mm in 2D (stable at 0.075; stable dt ~ dx^2) -> scale with dx,
% with 3D extra margin (max |k|^2 is 1.5x the 2D value). Override with CFL_IN.
CFL = min(0.15, 0.15 * dx/0.5e-3 / 1.5);
if exist('CFL_IN', 'var') && ~isempty(CFL_IN), CFL = CFL_IN; end
fprintf('CFL = %.4f\n', CFL);
if strcmp(RUN_MODE, 'timing'), t_end = 400 * CFL*dx/cpS; else, t_end = T_END; end   % 400 steps: timing + stability check
kgrid.makeTime(cpS, CFL, t_end);
t = kgrid.t_array;  Nt = numel(t);

%% SOURCE: 55 mm discs on the outer wall, 1 mm layer, inward normal
srcThi = 1e-3;
outerSurf = (Rxy > Rout - srcThi) & (Rxy <= Rout);      % 2D ring
source.u_mask = false(Nx, Ny, Nz);
elOf = zeros(Nx, Ny, Nz, 'uint8');
for n = 1:numOfEl
    dTheta = atan2(sin(phiXY - angles(n)), cos(phiXY - angles(n)));
    u2 = (Rout*dTheta).^2;
    pm = outerSurf & (u2 + (Z3 - zSrc).^2 <= trRad^2) & inZside;
    source.u_mask = source.u_mask | pm;
    elOf(pm) = n;
end
source_pixels = find(source.u_mask);
nSource = numel(source_pixels);
[ixs, iys, izs] = ind2sub([Nx Ny Nz], source_pixels);
rS  = hypot(x_vec(ixs), y_vec(iys));
nxS = -x_vec(ixs)./rS;  nyS = -y_vec(iys)./rS;
wallDispAmp = 4.3814e-7;  v0 = 2*pi*f0*wallDispAmp;   % 0.1101 m/s target face velocity
source.u_mode = 'additive';
sourceSig = single(v0 * sin(2*pi*f0*t));
if ~strcmp(RUN_MODE, 'geometry')
    source.ux = single(nxS) * sourceSig;
    source.uy = single(nyS) * sourceSig;
end

%% SENSOR: focus (axis, transducer height) + every 10th source voxel
[~, ixf] = min(abs(x_vec));  [~, iyf] = min(abs(y_vec));  [~, izf] = min(abs(z_vec - zSrc));
focus_mask = false(Nx, Ny, Nz);  focus_mask(ixf, iyf, izf) = true;
srcSub = source_pixels(1:10:end);
sensor.mask = focus_mask;  sensor.mask(srcSub) = true;
sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
sensIdx = find(sensor.mask);

%% CHECKS
Ntot = (Nx + 40)*(Ny + 40)*(Nz + 40);
fprintf('\n================ 3D GEOMETRY / MEDIUM CHECK ================\n');
fprintf('Grid %d x %d x %d (+PML 20 -> %.3g points), dx = %.3f mm; dt = %.3f ns; t_end = %.3f ms; Nt = %d\n', ...
    Nx, Ny, Nz, Ntot, dx*1e3, kgrid.dt*1e9, t_end*1e3, Nt);
fprintf('x,y: %.1f ... %.1f mm | z: %.1f ... %.1f mm (inner bottom %.1f, water surface %.1f, transducers %.1f mm)\n', ...
    x_vec(1)*1e3, x_vec(end)*1e3, z_vec(1)*1e3, z_vec(end)*1e3, zB*1e3, zT*1e3, zSrc*1e3);
fprintf('Voxels: water %d (water only %d), steel %d, rubber %d, foam %d, air %d\n', ...
    nnz(water_mask), nnz(waterOnly_mask), nnz(steel_mask), nnz(rub_mask), nnz(foam_mask), nnz(air_mask));
fprintf('Steel cells across the side wall at 0 / 180 deg (transducer height): %d / %d; bottom plate: %d\n', ...
    nnz(steel_mask(:, iyf, izf) & x_vec > 0), nnz(steel_mask(:, iyf, izf) & x_vec < 0), nnz(steel_mask(ixf, iyf, :)));
fprintf('Rubber / foam cells on the 180 deg ray: %d / %d (expected %d / %d)\n', ...
    nnz(rub_mask(:, iyf, izf) & x_vec < 0), nnz(foam_mask(:, iyf, izf) & x_vec < 0), round(t_rub/dx), round(t_foam/dx));
nPerEl = accumarray(double(elOf(source_pixels)), 1, [numOfEl 1])';
fprintf('Source: %d voxels (%s per element), all in steel: %d, z span %.1f ... %.1f mm\n', ...
    nSource, mat2str(nPerEl), all(steel_mask(source_pixels)), min(z_vec(izs))*1e3, max(z_vec(izs))*1e3);
fprintf('Disc area check: %.0f surface cells per element expected (pi a^2/dx^2)\n', pi*trRad^2/dx^2);
fprintf('Focus voxel: (%.1f, %.1f, %.1f) mm; face-velocity sensors: %d\n', x_vec(ixf)*1e3, y_vec(iyf)*1e3, z_vec(izf)*1e3, numel(srcSub));
memGrid = 300*Ntot/1e9;  memSrc = 2*nSource*Nt*4/1e9;  memRec = numel(sensIdx)*Nt*4*4/1e9;
fprintf('Memory estimate: fields ~%.1f GB + source signals %.1f GB + recorded series %.1f GB = %.1f GB\n', ...
    memGrid, memSrc, memRec, memGrid + memSrc + memRec);
useGPU = false;
try
    g = gpuDevice;  useGPU = true;
    fprintf('GPU: %s, available %.1f GB\n', g.Name, g.AvailableMemory/1e9);
    if memGrid + memSrc > 0.9*g.AvailableMemory/1e9
        warning('Estimated memory exceeds the free GPU memory -> running on the CPU (slow).');
        useGPU = false;
    end
catch
    fprintf('No usable CUDA GPU -> CPU\n');
end
fprintf('============================================================\n\n');

%% PLOT: density slices (XY at transducer height, XZ at y = 0)
fig = figure('Color', 'w', 'Position', [50 50 1500 600]);
subplot(1,2,1);
imagesc(x_vec*1e3, y_vec*1e3, log10(medium.density(:, :, izf))');
set(gca, 'YDir', 'normal'); axis image; hold on; clim([0 4]); colorbar;
sl = source.u_mask(:, :, izf);  [a1, b1] = find(sl);
plot(x_vec(a1)*1e3, y_vec(b1)*1e3, 'r.', 'MarkerSize', 4);
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('log_{10}\\rho, XY at transducer height z = %.0f mm (red = source)', z_vec(izf)*1e3));
subplot(1,2,2);
imagesc(x_vec*1e3, z_vec*1e3, log10(squeeze(medium.density(:, iyf, :)))');
set(gca, 'YDir', 'normal'); axis image; hold on; clim([0 4]); colorbar;
sl = squeeze(source.u_mask(:, iyf, :));  [a1, b1] = find(sl);
plot(x_vec(a1)*1e3, z_vec(b1)*1e3, 'r.', 'MarkerSize', 4);
xlabel('x [mm]'); ylabel('z [mm]');
title('log_{10}\rho, XZ at y = 0 (array at +x, layers at -x)');
print(fig, fullfile(figDir, [outTag 'geometry_check.png']), '-dpng', '-r130');

if strcmp(RUN_MODE, 'geometry')
    fprintf('Geometry check done.\n');
    return
end

%% SIMULATION
if useGPU, castType = 'gpuArray-single'; else, castType = 'single'; end
input_args = {'PlotSim', false, 'RecordMovie', false, 'DataCast', castType, ...
              'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2};
tic;
sensor_data = pstdElastic3D(kgrid, medium, source, sensor, input_args{:});
tSim = toc;
fprintf('Simulation time: %.1f min (%.3f s per step)\n', tSim/60, tSim/Nt);
clear source
f = fieldnames(sensor_data);
for k = 1:numel(f), sensor_data.(f{k}) = gather(sensor_data.(f{k})); end
for k = 1:numel(f)
    if any(~isfinite(sensor_data.(f{k})(:)))
        error('Simulation unstable: sensor_data.%s contains NaN/Inf.', f{k});
    end
end

if strcmp(RUN_MODE, 'timing')
    NtFull = ceil(T_END/kgrid.dt);
    fprintf('TIMING: %.3f s per step (incl. precomputation) -> T_END = %.2f ms (%d steps) ~ %.1f h\n', ...
        tSim/Nt, T_END*1e3, NtFull, tSim/Nt*NtFull/3600);
    return
end

%% FACE VELOCITY -> calibration (first burst)
[~, focusRow] = ismember(sub2ind([Nx Ny Nz], ixf, iyf, izf), sensIdx);
[~, subRows]  = ismember(srcSub, sensIdx);
nxSub = nxS(1:10:end);  nySub = nyS(1:10:end);
un = double(sensor_data.ux(subRows, :)).*nxSub + double(sensor_data.uy(subRows, :)).*nySub;
T0 = 1/f0;  nC = floor(t(end)/T0 + 1e-6);
Aun_cyc = zeros(size(un, 1), nC);  tc_u = ((1:nC) - 0.5)*T0;
for k = 1:nC
    idc = t >= (k-1)*T0 & t < k*T0;
    Aun_cyc(:, k) = fitAmp(un(:, idc), t(idc), 2*pi*f0);
end
selFB = tc_u >= FB_WIN(1) & tc_u <= FB_WIN(2);
Afb = mean(Aun_cyc(:, selFB), 'all');
calScale = v0/Afb;
fprintf('\nFace velocity, first burst %.3f-%.3f ms (%d cycles, %d sampled voxels): %.5f m/s per input %.5f m/s\n', ...
    FB_WIN*1e3, nnz(selFB), numel(srcSub), Afb, v0);
fprintf('  -> calScale = v0 / first-burst face velocity = %.5f (all results below are scaled)\n', calScale);

p_focus  = calScale*double(sensor_data.p(focusRow, :));
ux_focus = calScale*double(sensor_data.ux(focusRow, :));
uy_focus = calScale*double(sensor_data.uy(focusRow, :));
uz_focus = calScale*double(sensor_data.uz(focusRow, :));
env  = envelope_per_cycle(p_focus, t, f0);
envU = struct('a', sqrt(envelope_per_cycle(ux_focus, t, f0).a.^2 + envelope_per_cycle(uy_focus, t, f0).a.^2 + ...
              envelope_per_cycle(uz_focus, t, f0).a.^2), 'tc', env.tc);
fprintf('Focus: peak |p| %.2f kPa at %.3f ms; peak per-cycle |u| amplitude %.4f m/s\n', ...
    max(abs(p_focus))/1e3, t(find(abs(p_focus) == max(abs(p_focus)), 1))*1e3, max(envU.a));

figure('Color', 'w', 'Position', [100 100 1000 900]);
subplot(3,1,1);
plot(t*1e3, p_focus/1e3, 'Color', [0.6 0.6 0.6]); hold on; grid on;
plot(env.tc*1e3, env.a/1e3, 'r.-');
xlabel('Time [ms]'); ylabel('p [kPa]'); title('Pressure at the focus (axis, transducer height)');
subplot(3,1,2);
plot(t*1e3, ux_focus, 'b', t*1e3, uy_focus, 'r', t*1e3, uz_focus, 'g'); grid on;
xlabel('Time [ms]'); ylabel('u [m/s]'); legend({'u_x', 'u_y', 'u_z'}); title('Particle velocity at the focus');
subplot(3,1,3);
elSub = double(elOf(srcSub));
for n = 1:numOfEl, plot(tc_u*1e3, calScale*mean(Aun_cyc(elSub == n, :), 1), '.-'); hold on; end
plot(tc_u*1e3, calScale*mean(Aun_cyc, 1), 'k-', 'LineWidth', 2); yline(v0, 'k--', 'v_0'); grid on;
xlabel('Time [ms]'); ylabel('Amplitude [m/s]'); title('Per-cycle normal face velocity per element (scaled)');
print(gcf, fullfile(figDir, [outTag 'focus_facevel_' RUN_MODE '.png']), '-dpng', '-r130');

%% MAX |p| OVER THE WHOLE RUN: global water peak + slices
Pabs = calScale*max(abs(sensor_data.p_max_all), abs(sensor_data.p_min_all));   % single, Nx x Ny x Nz
clear sensor_data
Pw = Pabs;  Pw(~waterOnly_mask) = 0;
[pMax, iMax] = max(Pw(:));
[ixm, iym, izm] = ind2sub([Nx Ny Nz], iMax);
fprintf('\n--- GLOBAL 3D PRESSURE MAXIMUM IN WATER (whole run, scaled) ---\n');
fprintf('Max |p| = %.2f kPa at x = %.1f mm, y = %.1f mm, z = %.1f mm (r = %.1f mm; %.1f mm above the inner bottom)\n', ...
    pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3, z_vec(izm)*1e3, hypot(x_vec(ixm), y_vec(iym))*1e3, (z_vec(izm) - zB)*1e3);
Pint = Pw;  Pint(Rxy > Rin - 10e-3 | Z3 < zB + 10e-3 | Z3 > zT - 10e-3) = 0;   % >= 10 mm from wall, bottom, surface
[pInt, iInt] = max(Pint(:));  [a1, b1, c1] = ind2sub([Nx Ny Nz], iInt);
fprintf('Max |p| >= 10 mm from wall/bottom/surface: %.2f kPa at (%.1f, %.1f, %.1f) mm\n', ...
    pInt/1e3, x_vec(a1)*1e3, y_vec(b1)*1e3, z_vec(c1)*1e3);
fprintf('Max |p| at the focus voxel: %.2f kPa\n', Pabs(ixf, iyf, izf)/1e3);
regions = {'water only', waterOnly_mask; 'rubber', rub_mask; 'foam', foam_mask; 'steel', steel_mask; 'air', air_mask};
fprintf('Max |p| per region:\n');
for k = 1:size(regions, 1)
    Pr = Pabs;  Pr(~regions{k,2}) = 0;  [pk, ik] = max(Pr(:));  [a1, b1, c1] = ind2sub([Nx Ny Nz], ik);
    fprintf('  %-10s %10.2f kPa at (%.1f, %.1f, %.1f) mm\n', regions{k,1}, pk/1e3, x_vec(a1)*1e3, y_vec(b1)*1e3, z_vec(c1)*1e3);
end
clear Pr Pint

PwN = Pabs;  PwN(~waterOnly_mask) = nan;
Pxy = PwN(:, :, izm);  Pxz = squeeze(PwN(:, iym, :));  Pyz = squeeze(PwN(ixm, :, :));
figure('Color', 'w', 'Position', [50 50 900 750]);
imagesc(x_vec*1e3, y_vec*1e3, Pxy'/1e3);
set(gca, 'YDir', 'normal'); axis image; colormap(gray); cb = colorbar; cb.Label.String = 'max |p| [kPa]';
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('max |p|, water only, whole run: XY slice at z = %.1f mm (peak %.0f kPa at x = %.1f, y = %.1f mm)', ...
    z_vec(izm)*1e3, pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3));
print(gcf, fullfile(figDir, [outTag 'pmax_XY_peak_' RUN_MODE '.png']), '-dpng', '-r130');

figure('Color', 'w', 'Position', [50 50 1500 600]);
subplot(1,2,1);
imagesc(x_vec*1e3, z_vec*1e3, Pxz'/1e3); set(gca, 'YDir', 'normal'); axis image; colormap(gray); colorbar;
xlabel('x [mm]'); ylabel('z [mm]'); title(sprintf('max |p| [kPa], XZ slice at y = %.1f mm', y_vec(iym)*1e3));
subplot(1,2,2);
imagesc(y_vec*1e3, z_vec*1e3, Pyz'/1e3); set(gca, 'YDir', 'normal'); axis image; colormap(gray); colorbar;
xlabel('y [mm]'); ylabel('z [mm]'); title(sprintf('max |p| [kPa], YZ slice at x = %.1f mm', x_vec(ixm)*1e3));
print(gcf, fullfile(figDir, [outTag 'pmax_XZ_YZ_peak_' RUN_MODE '.png']), '-dpng', '-r130');

save(fullfile(scriptDir, [outTag 'results_' RUN_MODE '.mat']), ...
     'pMax', 'ixm', 'iym', 'izm', 'Pxy', 'Pxz', 'Pyz', 'x_vec', 'y_vec', 'z_vec', 'calScale', 'Afb', 'v0', ...
     'p_focus', 'ux_focus', 'uy_focus', 'uz_focus', 't', 'env', 'envU', 'Aun_cyc', 'tc_u', 'dx', 'T_END', '-v7.3');
save(fullfile(scriptDir, [outTag 'Pabs3D_' RUN_MODE '.mat']), 'Pabs', 'x_vec', 'y_vec', 'z_vec', '-v7.3');
fprintf('Saved results to %s\n', fullfile(scriptDir, [outTag 'results_' RUN_MODE '.mat']));

%% ---------------- local functions ----------------
function A = fitAmp(s, tt, w)
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
c = M \ s.';
A = hypot(c(1, :), c(2, :)).';
end

function env = envelope_per_cycle(p, t, f0)
T = 1/f0;  nC = floor(t(end)/T + 1e-6);
a = zeros(1, nC);  tc = zeros(1, nC);
for k = 1:nC
    idx = t >= (k-1)*T & t < k*T;
    a(k)  = fitAmp(p(idx), t(idx), 2*pi*f0);
    tc(k) = (k - 0.5)*T;
end
env = struct('a', a, 'tc', tc);
end
