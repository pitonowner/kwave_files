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
%   - the FIRST-BURST normal face velocity (2/f0 ... 0.55 ms, before the first
%     echo returns) is set to v0 = 0.1101 m/s. The additive source overshoots
%     (~30x at dx 1 mm), so the input is PRE-SCALED by AMP:
%       AMP_IN (if given) > <outTag>calibration.mat (RUN_MODE 'calibrate')
%       > calScale of an earlier post-scaled <outTag>results_onerun.mat
%       > none: AMP = 1 and the results are POST-scaled by v0/Afb
%     (linear model: pre- and post-scaling give the same result)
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
%   'calibrate'- run to the end of the first burst (0.55 ms) only, records the
%                face velocity, saves AMP = v0 / face velocity per unit input to
%                <outTag>calibration.mat (~45 % of a 1.2 ms onerun)
%   'onerun'   - full run to T_END: focus p and u, face velocity, max |p| over the
%                whole run in the whole grid; global water peak, XY slice at the
%                peak z (+ XZ / YZ slices). In the same run also:
%                  - highest (compression) and lowest (rarefaction) pressure in
%                    every voxel as separate signed maps
%                  - the pressure field at the MOMENT of the absolute maximum in
%                    water and the time of that moment (patched solver
%                    pstdElastic3D_peaksnap, k-Wave folder, copy in modified_kwave_solvers\)
% Other inputs: DX [m] (default 1e-3), AIR_RHO (default 12), T_END [s] (default 1.2e-3),
%   CFL_IN, AMP_IN (pre-scaling factor, overrides the calibration file)
%   e.g.  DX = 1e-3; T_END = 1.2e-3; RUN_MODE = 'onerun'; case2_elastic_311_rubfoam_3D

clearvars -except RUN_MODE AIR_RHO DX T_END CFL_IN AMP_IN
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
f0 = 40000;  
numOfEl = 8;  
angleSpac = 18;  
trDiam = 0.055;  
trRad = trDiam/2;
potDiam = 0.45;  
potHeight = 0.28;  
trHeight = 0.11;   % transducer centre above the inner bottom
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
medium.sound_speed_shear = cs;
medium.density = rho;
medium.alpha_coeff_compression = aC;
medium.alpha_coeff_shear = zeros(Nx, Ny, Nz, 'single');
clear cp cs rho aC

%% TIME
% CFL: the Kelvin-Voigt absorption (rubber, foam) is unstable at CFL 0.15 with
% dx = 0.25 mm in 2D (stable at 0.075; stable dt ~ dx^2) -> scale with dx,
% with 3D extra margin (max |k|^2 is 1.5x the 2D value). Override with CFL_IN.
CFL = min(0.15, 0.15 * dx/0.5e-3 / 1.5);
if exist('CFL_IN', 'var') && ~isempty(CFL_IN), CFL = CFL_IN; end
fprintf('CFL = %.4f\n', CFL);
switch RUN_MODE
    case 'timing',    t_end = 400 * CFL*dx/cpS;   % 400 steps: timing + stability check
    case 'calibrate', t_end = FB_WIN(2);          % first burst only
    otherwise,        t_end = T_END;
end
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
% pre-scaling factor AMP (see header)
calFile = fullfile(scriptDir, [outTag 'calibration.mat']);
oldRes  = fullfile(scriptDir, [outTag 'results_onerun.mat']);
AMP = 1;  preScaled = false;  ampSrc = 'none (post-scaling)';
if exist('AMP_IN', 'var') && ~isempty(AMP_IN)
    AMP = AMP_IN;  preScaled = true;  ampSrc = 'AMP_IN';
elseif ~strcmp(RUN_MODE, 'calibrate') && exist(calFile, 'file')
    S = load(calFile, 'AMP');  AMP = S.AMP;  preScaled = true;  ampSrc = calFile;
elseif ~strcmp(RUN_MODE, 'calibrate') && exist(oldRes, 'file')
    S = load(oldRes, 'calScale');  S.AMP = 1;  % older runs: input not pre-scaled
    if ismember('AMP', who('-file', oldRes)), S2 = load(oldRes, 'AMP'); S.AMP = S2.AMP; end
    AMP = S.AMP * S.calScale;  preScaled = true;  ampSrc = [oldRes ' (calScale of an earlier run)'];
end
if strcmp(RUN_MODE, 'calibrate'), AMP = 1; preScaled = false; ampSrc = 'none (calibration run)'; end
fprintf('Source pre-scaling: AMP = %.5f from %s (input amplitude %.5f m/s)\n', AMP, ampSrc, AMP*v0);
sourceSig = single(AMP * v0 * sin(2*pi*f0*t));
if ~strcmp(RUN_MODE, 'geometry')
    source.ux = single(nxS) * sourceSig;
    source.uy = single(nyS) * sourceSig;
end

%% SENSOR: focus (axis, transducer height) + every 10th source voxel
[~, ixf] = min(abs(x_vec));  [~, iyf] = min(abs(y_vec));  [~, izf] = min(abs(z_vec - zSrc));
focus_mask = false(Nx, Ny, Nz);  focus_mask(ixf, iyf, izf) = true;
srcSub = source_pixels(1:10:end);
sensor.mask = focus_mask;  sensor.mask(srcSub) = true;
if strcmp(RUN_MODE, 'calibrate')
    sensor.record = {'p', 'u'};                 % face velocity only, no full-grid maps
else
    sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
    sensor.snap_mask = waterOnly_mask;          % field kept at the moment of the highest |p| in water
end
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
    %% 3D GEOMETRY PLOT: vessel (see-through), layers, transducer voxels per element
    fig3 = figure('Color', 'w', 'Position', [50 50 1200 950]);  hold on;  hL = [];  lL = {};
    th = linspace(0, 2*pi, 181);
    [TH, ZZ] = meshgrid(th, [zB - wallThi, zT]);
    hL(end+1) = surf(Rout*cos(TH)*1e3, Rout*sin(TH)*1e3, ZZ*1e3, 'FaceColor', [0.55 0.55 0.6], ...
        'FaceAlpha', 0.12, 'EdgeColor', 'none');  lL{end+1} = 'steel wall (1.7 mm)';
    [RR, TT] = meshgrid([0 Rout], th);
    surf(RR.*cos(TT)*1e3, RR.*sin(TT)*1e3, (zB - wallThi)*1e3*ones(size(RR)), 'FaceColor', [0.55 0.55 0.6], ...
        'FaceAlpha', 0.3, 'EdgeColor', 'none');
    [RR, TT] = meshgrid([0 Rin], th);
    hL(end+1) = surf(RR.*cos(TT)*1e3, RR.*sin(TT)*1e3, zT*1e3*ones(size(RR)), 'FaceColor', [0.3 0.6 1], ...
        'FaceAlpha', 0.12, 'EdgeColor', 'none');  lL{end+1} = 'water surface';
    plot3(Rout*cos(th)*1e3, Rout*sin(th)*1e3, (zB - wallThi)*1e3*ones(size(th)), 'Color', [0.4 0.4 0.45]);
    plot3(Rout*cos(th)*1e3, Rout*sin(th)*1e3, zT*1e3*ones(size(th)), 'Color', [0.4 0.4 0.45]);
    ph = deg2rad(phi_arr + 180) + linspace(-1, 1, 99)*deg2rad(halfWidth);
    [PH, ZA] = meshgrid(ph, [zB zT]);
    hL(end+1) = surf(R1*cos(PH)*1e3, R1*sin(PH)*1e3, ZA*1e3, 'FaceColor', [0.15 0.15 0.15], ...
        'FaceAlpha', 0.35, 'EdgeColor', 'none');  lL{end+1} = sprintf('rubber %g mm (inner face)', t_rub*1e3);
    hL(end+1) = surf(R2*cos(PH)*1e3, R2*sin(PH)*1e3, ZA*1e3, 'FaceColor', [1 0.75 0.2], ...
        'FaceAlpha', 0.35, 'EdgeColor', 'none');  lL{end+1} = sprintf('foam %g mm (inner face)', t_foam*1e3);
    cols = zeros(numOfEl, 3);  elS = elOf(source_pixels);     % all transducers black
    for n = 1:numOfEl
        sel = elS == n;
        h = scatter3(x_vec(ixs(sel))*1e3, y_vec(iys(sel))*1e3, z_vec(izs(sel))*1e3, 8, cols(n, :), 'filled', ...
            'MarkerFaceAlpha', 0.45);
        if n == 1, hL(end+1) = h; lL{end+1} = 'transducer voxels (source)'; end %#ok<AGROW>
    end
    hL(end+1) = plot3(x_vec(ixf)*1e3, y_vec(iyf)*1e3, z_vec(izf)*1e3, 'k+', 'MarkerSize', 14, 'LineWidth', 2);
    lL{end+1} = 'focus (axis, transducer height)';
    if exist(oldRes, 'file')
        Rr = load(oldRes, 'ixm', 'iym', 'izm', 'pMax', 'x_vec', 'y_vec', 'z_vec');
        pk = [Rr.x_vec(Rr.ixm), Rr.y_vec(Rr.iym), Rr.z_vec(Rr.izm)]*1e3;
        hL(end+1) = plot3(pk(1), pk(2), pk(3), 'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r');
        lL{end+1} = sprintf('max |p| of last onerun: %.0f kPa at (%.1f, %.1f, %.1f) mm', Rr.pMax/1e3, pk);
        plot3([pk(1) pk(1)], [pk(2) pk(2)], [zB pk(3)/1e3]*1e3, 'r:', 'LineWidth', 1.5);
    end
    axis equal;  grid on;  view(65, 15);              % camera on the array side (+x), layers behind
    xlabel('x [mm]');  ylabel('y [mm]');  zlabel('z [mm]');
    legend(hL, lL, 'Location', 'southoutside', 'NumColumns', 2);
    title(sprintf('3D geometry, dx = %g mm: %d transducers (55 mm discs, %d voxels), layers on +-%d deg arc', ...
        dx*1e3, numOfEl, nSource, halfWidth));
    print(fig3, fullfile(figDir, [outTag 'geometry3D.png']), '-dpng', '-r130');
    savefig(fig3, fullfile(figDir, [outTag 'geometry3D.fig']));   % open in MATLAB to rotate
    fprintf('3D geometry plot saved (%s geometry3D.png / .fig)\n', outTag);
    fprintf('Geometry check done.\n');
    return
end

%% SIMULATION
if useGPU, castType = 'gpuArray-single'; else, castType = 'single'; end
input_args = {'PlotSim', false, 'RecordMovie', false, 'DataCast', castType, ...
              'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2};
if strcmp(RUN_MODE, 'calibrate')
    solver = @pstdElastic3D;
else
    if ~exist('pstdElastic3D_peaksnap', 'file')
        error('pstdElastic3D_peaksnap.m not found: copy it from modified_kwave_solvers\\ to the k-Wave folder.');
    end
    solver = @pstdElastic3D_peaksnap;           % same computation + field at the moment of the maximum
end
tic;
sensor_data = solver(kgrid, medium, source, sensor, input_args{:});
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
fprintf('\nFace velocity, first burst %.3f-%.3f ms (%d cycles, %d sampled voxels): %.5f m/s (input amplitude %.5f m/s, AMP = %.5f)\n', ...
    FB_WIN*1e3, nnz(selFB), numel(srcSub), Afb, AMP*v0, AMP);
fprintf('  per-element first-burst face velocity [m/s]: %s\n', ...
    mat2str(accumarray(double(elOf(srcSub)), mean(Aun_cyc(:, selFB), 2), [numOfEl 1], @mean)', 4));
if strcmp(RUN_MODE, 'calibrate')
    AMP = AMP * v0/Afb;                         % input factor giving first-burst face velocity v0
    save(calFile, 'AMP', 'Afb', 'v0', 'dx', 'CFL', 'FB_WIN', 'Aun_cyc', 'tc_u');
    fprintf('CALIBRATION: AMP = %.5f (additive overshoot %.1fx) saved to %s\n', AMP, 1/AMP, calFile);
    return
end
if preScaled
    calScale = 1;
    fprintf('  pre-scaled: first-burst face velocity / v0 = %.3f (should be ~1); no post-scaling\n', Afb/v0);
else
    calScale = v0/Afb;
    fprintf('  -> calScale = v0 / first-burst face velocity = %.5f (all results below are scaled)\n', calScale);
end
fprintf('  face velocity / v0 over the run (mean of all elements, every 5th cycle): %s\n', ...
    mat2str(calScale*mean(Aun_cyc(:, 1:5:end), 1)/v0, 3));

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
PmaxAll = calScale*sensor_data.p_max_all;       % highest pressure in every voxel (signed)
PminAll = calScale*sensor_data.p_min_all;       % lowest pressure in every voxel (signed)
pField  = calScale*sensor_data.p_snap;          % field at the moment of the absolute maximum (signed)
itPeak  = sensor_data.snap_index;  tPeak = t(itPeak);
pWaterMax_t = calScale*sensor_data.snap_max_abs;   % highest |p| anywhere in water at every time step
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
pPeak = double(pField(ixm, iym, izm));          % signed pressure of the absolute maximum
fprintf('Moment of the absolute maximum: t = %.5f ms (step %d of %d), p = %+.2f kPa, |p| / max |p| = %.4f (should be 1)\n', ...
    tPeak*1e3, itPeak, Nt, pPeak/1e3, abs(pPeak)/double(pMax));
if abs(abs(pPeak)/double(pMax) - 1) > 1e-3
    warning('The saved field does not contain the absolute maximum of the map.');
end
Pr = PmaxAll;  Pr(~waterOnly_mask) = -inf;  [pPos, ik] = max(Pr(:));  [a1, b1, c1] = ind2sub([Nx Ny Nz], ik);
posPos = [x_vec(a1), y_vec(b1), z_vec(c1)];
fprintf('Highest pressure in water (compression): %+.2f kPa at (%.1f, %.1f, %.1f) mm\n', pPos/1e3, posPos*1e3);
Pr = PminAll;  Pr(~waterOnly_mask) = inf;   [pNeg, ik] = min(Pr(:));  [a1, b1, c1] = ind2sub([Nx Ny Nz], ik);
posNeg = [x_vec(a1), y_vec(b1), z_vec(c1)];
fprintf('Lowest pressure in water (rarefaction):  %+.2f kPa at (%.1f, %.1f, %.1f) mm\n', pNeg/1e3, posNeg*1e3);
regions = {'water only', waterOnly_mask; 'rubber', rub_mask; 'foam', foam_mask; 'steel', steel_mask; 'air', air_mask};
fprintf('Max |p| per region:\n');
for k = 1:size(regions, 1)
    Pr = Pabs;  Pr(~regions{k,2}) = 0;  [pk, ik] = max(Pr(:));  [a1, b1, c1] = ind2sub([Nx Ny Nz], ik);
    fprintf('  %-10s %10.2f kPa at (%.1f, %.1f, %.1f) mm\n', regions{k,1}, pk/1e3, x_vec(a1)*1e3, y_vec(b1)*1e3, z_vec(c1)*1e3);
end
clear Pr Pint

% ---- figures: water only, everything else grey, vessel wall dashed ----
PwN = Pabs;  PwN(~waterOnly_mask) = nan;
Pxy = PwN(:, :, izm);  Pxz = squeeze(PwN(:, iym, :));  Pyz = squeeze(PwN(ixm, :, :));
clear PwN
Rw = Rout - wallThi/2;  zBw = zB - wallThi/2;                    % wall drawn at mid-thickness
th = linspace(0, 2*pi, 721);
wXY = [Rw*cos(th); Rw*sin(th)];                                  % wall outline in each plane
xw = sqrt(Rw^2 - y_vec(iym)^2);  wXZ = [-xw -xw xw xw; zT zBw zBw zT];
yw = sqrt(Rw^2 - x_vec(ixm)^2);  wYZ = [-yw -yw yw yw; zT zBw zBw zT];
strXY = sprintf('XY plane, z = %.1f mm', z_vec(izm)*1e3);
strXZ = sprintf('XZ plane, y = %.1f mm', y_vec(iym)*1e3);
strYZ = sprintf('YZ plane, x = %.1f mm', x_vec(ixm)*1e3);
str3D = sprintf('f = %g kHz (3D model)', f0/1e3);
up = linspace(0, 1, 128)';
cmBWR  = [up, up, ones(128, 1); ones(128, 1), flipud(up), flipud(up)];   % blue - white - red
cmRed  = cmBWR(129:256, :);  cmBlue = cmBWR(1:128, :);
L = double(pMax)/1e3;                                            % common colour limit [kPa]

% maximum |p| over the whole run
figure('Color', 'w', 'Position', [50 50 860 720]);
plotSlice(x_vec, y_vec, Pxy, wXY, gray, [0 L], 'x [mm]', 'y [mm]', ...
    {'Maximum acoustic pressure max|p|', [strXY ', ' str3D]});
print(gcf, fullfile(figDir, [outTag 'pmax_XY_peak_' RUN_MODE '.png']), '-dpng', '-r200');

figure('Color', 'w', 'Position', [50 50 1500 600]);
subplot(1,2,1);
plotSlice(x_vec, z_vec, Pxz, wXZ, gray, [0 L], 'x [mm]', 'z [mm]', {'Maximum acoustic pressure max|p|', [strXZ ', ' str3D]});
subplot(1,2,2);
plotSlice(y_vec, z_vec, Pyz, wYZ, gray, [0 L], 'y [mm]', 'z [mm]', {'Maximum acoustic pressure max|p|', [strYZ ', ' str3D]});
print(gcf, fullfile(figDir, [outTag 'pmax_XZ_YZ_peak_' RUN_MODE '.png']), '-dpng', '-r130');

% highest and lowest pressure of every voxel over the whole run (same colour range)
Pr = PmaxAll;  Pr(~waterOnly_mask) = nan;  PhiXY = Pr(:, :, izm);  PhiXZ = squeeze(Pr(:, iym, :));
Pr = PminAll;  Pr(~waterOnly_mask) = nan;  PloXY = Pr(:, :, izm);  PloXZ = squeeze(Pr(:, iym, :));
figure('Color', 'w', 'Position', [50 50 1400 1100]);
subplot(2,2,1);
plotSlice(x_vec, y_vec, PhiXY, wXY, cmRed, [0 L], 'x [mm]', 'y [mm]', {'Maximum (compression) pressure', [strXY ', ' str3D]});
subplot(2,2,2);
plotSlice(x_vec, y_vec, PloXY, wXY, cmBlue, [-L 0], 'x [mm]', 'y [mm]', {'Minimum (rarefaction) pressure', [strXY ', ' str3D]});
subplot(2,2,3);
plotSlice(x_vec, z_vec, PhiXZ, wXZ, cmRed, [0 L], 'x [mm]', 'z [mm]', {'Maximum (compression) pressure', [strXZ ', ' str3D]});
subplot(2,2,4);
plotSlice(x_vec, z_vec, PloXZ, wXZ, cmBlue, [-L 0], 'x [mm]', 'z [mm]', {'Minimum (rarefaction) pressure', [strXZ ', ' str3D]});
print(gcf, fullfile(figDir, [outTag 'pmax_pmin_' RUN_MODE '.png']), '-dpng', '-r150');

% pressure field at the moment of the absolute maximum (one time step)
Pr = pField;  Pr(~waterOnly_mask) = nan;
PfXY = Pr(:, :, izm);  PfXZ = squeeze(Pr(:, iym, :));  PfYZ = squeeze(Pr(ixm, :, :));
clear Pr
strT = sprintf('Acoustic pressure at the moment of the absolute maximum, t = %.4f ms', tPeak*1e3);
figure('Color', 'w', 'Position', [50 50 860 720]);
plotSlice(x_vec, y_vec, PfXY, wXY, cmBWR, [-L L], 'x [mm]', 'y [mm]', {strT, [strXY ', ' str3D]});
print(gcf, fullfile(figDir, [outTag 'peakfield_XY_' RUN_MODE '.png']), '-dpng', '-r200');

figure('Color', 'w', 'Position', [50 50 1500 600]);
subplot(1,2,1);
plotSlice(x_vec, z_vec, PfXZ, wXZ, cmBWR, [-L L], 'x [mm]', 'z [mm]', [strXZ ', ' str3D]);
subplot(1,2,2);
plotSlice(y_vec, z_vec, PfYZ, wYZ, cmBWR, [-L L], 'y [mm]', 'z [mm]', [strYZ ', ' str3D]);
sgtitle(strT);
print(gcf, fullfile(figDir, [outTag 'peakfield_XZ_YZ_' RUN_MODE '.png']), '-dpng', '-r130');

% highest |p| anywhere in the water at every time step
figure('Color', 'w', 'Position', [100 100 1000 400]);
plot(t*1e3, pWaterMax_t/1e3, 'Color', [0.4 0.4 0.4]); hold on; grid on;
plot(tPeak*1e3, pWaterMax_t(itPeak)/1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
xlabel('Time [ms]'); ylabel('max|p| in water [kPa]');
title(sprintf('Highest |p| anywhere in the water at each moment; absolute maximum %.0f kPa at t = %.4f ms', L, tPeak*1e3));
print(gcf, fullfile(figDir, [outTag 'peaktime_' RUN_MODE '.png']), '-dpng', '-r130');
save(fullfile(scriptDir, [outTag 'results_' RUN_MODE '.mat']), ...
     'pMax', 'ixm', 'iym', 'izm', 'Pxy', 'Pxz', 'Pyz', 'x_vec', 'y_vec', 'z_vec', 'calScale', 'Afb', 'v0', 'AMP', ...
     'p_focus', 'ux_focus', 'uy_focus', 'uz_focus', 't', 'env', 'envU', 'Aun_cyc', 'tc_u', 'dx', 'T_END', ...
     'tPeak', 'itPeak', 'pPeak', 'pPos', 'posPos', 'pNeg', 'posNeg', 'pWaterMax_t', ...
     'PhiXY', 'PhiXZ', 'PloXY', 'PloXZ', 'PfXY', 'PfXZ', 'PfYZ', '-v7.3');
save(fullfile(scriptDir, [outTag 'Pabs3D_' RUN_MODE '.mat']), 'Pabs', 'x_vec', 'y_vec', 'z_vec', '-v7.3');
% signed 3D fields: highest, lowest, and at the moment of the absolute maximum
save(fullfile(scriptDir, [outTag 'Pfields3D_' RUN_MODE '.mat']), 'PmaxAll', 'PminAll', 'pField', 'tPeak', ...
     'itPeak', 'waterOnly_mask', 'x_vec', 'y_vec', 'z_vec', '-v7.3');
fprintf('Saved results to %s\n', fullfile(scriptDir, [outTag 'results_' RUN_MODE '.mat']));

%% ---------------- local functions ----------------
function plotSlice(a, b, P, wall, cmap, lims, xl, yl, ttl)
% slice P(a, b) [Pa] in kPa; NaN (not water) grey, vessel wall dashed
P = double(P)/1e3;
imagesc(a*1e3, b*1e3, P', 'AlphaData', ~isnan(P'));
set(gca, 'YDir', 'normal', 'Color', [0.75 0.75 0.75]); axis image; hold on;
colormap(gca, cmap);  clim(lims);
hW = plot(wall(1, :)*1e3, wall(2, :)*1e3, 'k--', 'LineWidth', 1.5);
legend(hW, 'vessel wall', 'Location', 'northeast');
xlabel(xl);  ylabel(yl);  title(ttl);
cb = colorbar;  title(cb, 'kPa');
end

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
