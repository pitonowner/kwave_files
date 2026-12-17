% case2_elastic_311_rubfoam_v3_air.m
% v3 changes vs case2_elastic_311_rubfoam_v2_fullmap.m:
%   - real wall thickness wallThi = 1.7 mm (no doubling; 3.4 cells at dx = 0.5 mm)
%   - AIR outside the steel (instead of water), then the PML at the grid edge:
%       c = 343 m/s, rho = AIR_RHO (default 1.2 kg/m^3; fallback 12 if the
%       steel/air interface is unstable). Normal-incidence power transmission
%       steel -> outside: ~0.018 % (rho 1.2), ~0.18 % (rho 12)
%       set AIR_RHO before calling, e.g.  AIR_RHO = 12; RUN_MODE = 'onerun'; ...
%   - output files rubfoam_v3air_* (rho = 1.2) or rubfoam_v3air_rho12_* etc.
%
% Grid spacing and pre-scaling (added 2026-12-10):
%   - DX (set before calling): grid step, default 0.5e-3; 0.25e-3 gives 7 cells
%     across the 1.7 mm wall (no cell-to-cell zigzag, see tests/resolution_test.m).
%     Domain stays ~520 mm; output tag gets _dx0.25 etc. when DX ~= 0.5 mm.
%   - RUN_MODE = 'calibrate': 0.55 ms run (first burst, before the first echo
%     returns to the transducer wall). Saves AMP = v0 / (first-burst face
%     velocity per unit input) to <tag>calibration.mat.
%   - other modes: if <tag>calibration.mat exists, the INPUT is multiplied by AMP
%     (pre-scaling) and the results are not post-scaled; the first-burst face
%     velocity is printed as a check (should be ~v0). Without a calibration
%     file the results are post-scaled with the first-burst face velocity.
%   - the face velocity is saved only as per-cycle amplitudes (Aun_cyc), not as
%     the full time series (that was ~300 MB per run).
%   Typical use:  DX = 0.25e-3; AIR_RHO = 12; RUN_MODE = 'calibrate'; case2_elastic_311_rubfoam_v3_air
%                 DX = 0.25e-3; AIR_RHO = 12; RUN_MODE = 'onerun';    case2_elastic_311_rubfoam_v3_air
%
% v2_fullmap extras kept (RUN_MODE = 'onerun'):
%   - max |p| over the whole run for the FULL domain (water inside, rubber,
%     foam, steel, air outside), saved unmasked + region masks, and plotted
%     per region (steel on its own scale)
%   - normal face velocity at the sampled source pixels for the WHOLE run
%
% Original v2 header:
% Based on case2_elastic_311_foam.m: 4 mm EPDM rubber layer between the steel
% and the 13 mm EPDM foam, on the wall arc opposite the transducers
% (2D horizontal plane, no floor). Additive velocity source, 3 ms run.
%
% v2 changes vs case2_elastic_311_rubfoam.m (that version is numerically
% unstable: p -> Inf/NaN within ~6 us):
%   - source.u_mode = 'additive': the 'dirichlet' velocity source of
%     pstdElastic2D blows up at the source pixels in the steel (also with a
%     smaller dt and a 1-cell source layer)
%   - CFL 0.15 instead of 0.3 (dt 13 ns): the Kelvin-Voigt absorption of the
%     rubber is unstable at CFL 0.3 (stable with rubber alpha = 0 or CFL <= 0.15)
%   - the model is linear, so pressures are scaled after the run by
%     calScale = v0 / (recorded normal face velocity, last 10 cycles, mean over
%     the sampled source pixels) -> results correspond to face velocity v0
%     (same idea as the calibrate step of case2_elastic_311_foam.m, in one run)
%   - output files rubfoam_v2_*
%
% RUN_MODE (set before calling; survives the clear below):
%   'geometry' - build the model, run the checks, plot medium.density. No simulation.
%   'focus'    - 3 ms run: p at the focus for the full run (+ u at every 10th
%                source pixel, for the face-velocity scaling)
%   'maxmap'   - 3 ms run: max |p| map over the last 10 cycles only (water mask);
%                correct only with a calibration file (pre-scaled), else raw
%   'onerun'   - one 3 ms run: focus p for the full run + max |p| map over the
%                WHOLE run (k-Wave's record_start_index applies to every
%                recorded quantity, so one run cannot do both exactly)
%   'peakfield' - pressure field at the MOMENT of the absolute maximum in water.
%                Needs <tag>maxmap_onerun.mat (position of the maximum), so run
%                'onerun' with the same settings first. Two simulations:
%                  step 1: full run, p(t) at that point -> time of the maximum
%                          (saved in <tag>peaktime.mat and reused next time)
%                  step 2: run that stops at that time step, saves the whole
%                          field (k-Wave 'p_final') in <tag>peakfield.mat
%
% Changes vs case2_elastic_311_foam.m:
%   - rubber layer R1 = R_in - t_rub ... R_in; foam moved 4 mm inward (R2 ... R1)
%   - separate calibrate run replaced by scaling with the face velocity
%     recorded in the same run (see v2 changes above)
%   - t_end = 3 ms; sensor setup per RUN_MODE (see above)
%   - 'DataCast' = 'gpuArray-single' if a CUDA GPU is usable, else 'single'

clearvars -except RUN_MODE AIR_RHO DX NOLAYERS CFL_IN
if ~exist('RUN_MODE', 'var') || isempty(RUN_MODE), RUN_MODE = 'geometry'; end
if ~exist('AIR_RHO', 'var') || isempty(AIR_RHO), AIR_RHO = 1.2; end   % [kg/m^3]
if ~exist('DX', 'var') || isempty(DX), DX = 0.5e-3; end                % [m]
if ~exist('NOLAYERS', 'var') || isempty(NOLAYERS), NOLAYERS = false; end   % true: steel only, no rubber/foam
if AIR_RHO == 1.2, outTag = 'rubfoam_v3air_'; else, outTag = sprintf('rubfoam_v3air_rho%g_', AIR_RHO); end
if abs(DX - 0.5e-3) > 1e-9, outTag = sprintf('%sdx%g_', outTag, DX*1e3); end
if NOLAYERS, outTag = [outTag 'nolayers_']; end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');   % PNG figures go here
if ~exist(figDir, 'dir'), mkdir(figDir); end
calFile = fullfile(scriptDir, [outTag 'calibration.mat']);
FB_WIN = [2/40e3, 0.55e-3];                     % first burst [s]: before the first echo is back
fprintf('RUN_MODE = %s, DX = %.3f mm, AIR_RHO = %g, tag %s\n', RUN_MODE, DX*1e3, AIR_RHO, outTag);

%% GRID (~520 mm domain; Nx + 2*PML with prime factors <= 7 for fast FFTs)
dx = DX;  dy = DX;
Nx = round(0.52/dx);
while max(factor(Nx + 40)) > 7, Nx = Nx + 1; end
Ny = Nx;
kgrid = kWaveGrid(Nx, dx, Ny, dy);

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 8;
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diametr of transduser
potDiam = 0.45;
arrayRadius = potDiam / 2;

%% STEEL POT GEOMETRY
wallThi = 0.0017;   % real wall thickness (no doubling)
Rout = arrayRadius + wallThi;

x_vec = kgrid.x_vec(:);
y_vec = kgrid.y_vec(:);
[Xxy, Yxy] = ndgrid(x_vec, y_vec);
Rxy = hypot(Xxy, Yxy);

inner_mask = Rxy <= arrayRadius;
outer_mask = Rxy <= Rout;
steel_mask = outer_mask & ~inner_mask;
water_mask = inner_mask;

%% MEDIUM
waterCp = 1480;  water_cs = 0;  waterRho = 1000;
steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;   % 304 steel

medium.sound_speed_compression = waterCp * ones(Nx,Ny);
medium.sound_speed_shear       = water_cs * ones(Nx,Ny);
medium.density                 = waterRho * ones(Nx,Ny);
medium.sound_speed_compression(steel_mask) = steel_cp;
medium.sound_speed_shear(steel_mask)       = steel_cs;
medium.density(steel_mask)                 = steel_rho;
medium.alpha_coeff_compression = zeros(Nx,Ny);
medium.alpha_coeff_shear       = zeros(Nx,Ny);

% AIR outside the steel (up to the grid edge; the PML is added outside the grid)
air_cp = 343;
air_mask = ~outer_mask;
medium.sound_speed_compression(air_mask) = air_cp;
medium.sound_speed_shear(air_mask)       = 0;
medium.density(air_mask)                 = AIR_RHO;

%% ARC GEOMETRY (transducer angles)
arcSize    = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles     = deg2rad(angles_deg);

%% EPDM RUBBER + FOAM LAYERS (lossy fluids, no shear)
f0 = freq;
% foam (values unchanged)
t_foam   = 13e-3;  rho_foam = 93.04;  c_foam = 60;   eta_foam = 0.1;
alpha_foam = 20*log10(exp(1))*(2*pi*f0*eta_foam/(2*c_foam))/100/(f0/1e6)^2;  % ~11370
% rubber
t_rub    = 4e-3;   rho_rub  = 1435.8; c_rub  = 1250; eta_rub  = 0.2;
alpha_rub  = 20*log10(exp(1))*(2*pi*f0*eta_rub/(2*c_rub))/100/(f0/1e6)^2;    % ~1092

xc = 0; yc = 0;                  % array / pot centre [m]
R_in    = arrayRadius;           % inner wall radius [m]
phi_arr = mean(angles_deg);      % array centre angle [deg]
halfWidth = 97;                  % [deg]
R1 = R_in - t_rub;               % rubber / foam interface
R2 = R1 - t_foam;                % foam inner surface

fn = {'sound_speed_compression', 'sound_speed_shear', 'density', ...
      'alpha_coeff_compression', 'alpha_coeff_shear'};
for k = 1:numel(fn)
    if ~isfield(medium, fn{k}), medium.(fn{k}) = 0; end
    if isscalar(medium.(fn{k})), medium.(fn{k}) = medium.(fn{k}) * ones(Nx, Ny); end
end
medium0 = medium;                % copy before the layers, for the checks

[X, Y] = ndgrid(kgrid.x_vec, kgrid.y_vec);
r    = hypot(X - xc, Y - yc);
phi  = atan2(Y - yc, X - xc);
dphi = angle(exp(1i*(phi - deg2rad(phi_arr + 180))));
inArc = abs(dphi) <= deg2rad(halfWidth);

tol = 1e-6*dx;                   % round-off guard: nodes exactly on R1/R2/R_in
% rubber up to the steel: water_mask (r <= R_in) is the outer limit, so the
% nodes lying exactly on r = R_in (x or y axis) do not stay as a water gap
rub_mask  = (r >= R1 - tol) & inArc & water_mask;
foam_mask = (r >= R2 - tol & r < R1 - tol)   & inArc & water_mask;   % foam moved 4 mm inward
if NOLAYERS                       % steel only: all water, no absorber layers
    rub_mask(:) = false;  foam_mask(:) = false;
    fprintf('NOLAYERS = true: no rubber / foam (steel wall only)\n');
end

medium.sound_speed_compression(rub_mask) = c_rub;
medium.sound_speed_shear(rub_mask)       = 0;
medium.density(rub_mask)                 = rho_rub;
medium.alpha_coeff_compression(rub_mask) = alpha_rub;
medium.alpha_coeff_shear(rub_mask)       = 0;

medium.sound_speed_compression(foam_mask) = c_foam;
medium.sound_speed_shear(foam_mask)       = 0;
medium.density(foam_mask)                 = rho_foam;
medium.alpha_coeff_compression(foam_mask) = alpha_foam;
medium.alpha_coeff_shear(foam_mask)       = 0;

waterOnly_mask = water_mask & ~rub_mask & ~foam_mask;


%% TIME ARRAY
t_end = 3e-3;
if strcmp(RUN_MODE, 'calibrate'), t_end = FB_WIN(2) + 1/f0; end   % first burst only
if strcmp(RUN_MODE, 'stabtest'), t_end = 0.1e-3; end                % short stability check
% CFL: 0.3 is unstable with the lossy rubber at dx = 0.5 mm, 0.15 is stable.
% The Kelvin-Voigt absorption term is diffusion-like (stable dt ~ dx^2), the
% CFL limit only ~ dx, so the CFL number has to shrink ~ dx for finer grids
% (dx = 0.25 mm at CFL 0.15 blew up). Override with CFL_IN.
CFL = 0.15 * min(1, dx/0.5e-3);
if exist('CFL_IN', 'var') && ~isempty(CFL_IN), CFL = CFL_IN; end
fprintf('CFL = %.4f\n', CFL);
kgrid.makeTime(max(medium.sound_speed_compression(:)), CFL, t_end);
t  = kgrid.t_array;
Nt = numel(t);
T  = 1/f0;
n10 = round(10*T/kgrid.dt);              % samples in the last 10 cycles
idxLast10 = Nt - n10 + 1;

xTr = Rout*cos(angles);                  % transducer centres [m]
yTr = Rout*sin(angles);

%% ARC-SHAPED TRANSDUCER SOURCE MASKS (unchanged)
thetaGrid = atan2(Yxy, Xxy);
srcThi = 1e-3;                                         % physical source-layer thickness [m]
outerSurfaceMask = steel_mask & (Rxy >= Rout - srcThi);

patch_masks = cell(1, numOfEl);
source.u_mask = false(Nx, Ny);
for n = 1:numOfEl
   dTheta = atan2(sin(thetaGrid - angles(n)), cos(thetaGrid - angles(n)));
   u = Rout*dTheta;
   patch_masks{n} = outerSurfaceMask & (u.^2 <= (trDiam/2)^2);
   source.u_mask = source.u_mask | patch_masks{n};
end

%% FOCUS
focus_xy = [0 0];
[~, ixf] = min(abs(x_vec - focus_xy(1)));
[~, iyf] = min(abs(y_vec - focus_xy(2)));
focus_mask = false(Nx, Ny);
focus_mask(ixf, iyf) = true;

%% SOURCE SIGNAL: additive, along the local inward normal
% input amplitude = AMP * v0; AMP from the calibration file (pre-scaling) so
% that the first-burst face velocity is v0; AMP = 1 in 'calibrate' mode or
% when no calibration file exists (then post-scaled with the first burst)
wallDispAmp = 4.3814e-7;               % COMSOL calibrated face displacement d0 [m]
v0 = 2*pi*f0*wallDispAmp;              % 0.1101 m/s target face velocity
source.u_mode = 'additive';            % 'dirichlet' is unstable in pstdElastic2D here
AMP = 1;
if ~any(strcmp(RUN_MODE, {'calibrate', 'geometry'}))
    if exist(calFile, 'file')
        Ccal = load(calFile);
        if abs(Ccal.dx - dx) > 1e-12 || Ccal.AIR_RHO ~= AIR_RHO
            error('Calibration file %s was made for another dx / AIR_RHO.', calFile);
        end
        AMP = Ccal.calFB;
        fprintf('Pre-scaling: AMP = %.5f from %s (input amplitude %.5f m/s)\n', AMP, calFile, AMP*v0);
    else
        warning('No calibration file %s: input not pre-scaled, results post-scaled with the first burst.', calFile);
    end
end
sourceSig = single(AMP * v0 * sin(2*pi*f0*t));

source_pixels = find(source.u_mask);
nSource = numel(source_pixels);
[ixs, iys] = ind2sub([Nx, Ny], source_pixels);
rS  = hypot(x_vec(ixs), y_vec(iys));
nxS = -x_vec(ixs) ./ rS;               % inward normal (unchanged)
nyS = -y_vec(iys) ./ rS;
if ~strcmp(RUN_MODE, 'geometry')
    source.ux = single(nxS) * sourceSig;
    source.uy = single(nyS) * sourceSig;
end

%% SENSOR
srcSub = source_pixels(1:10:end);      % every 10th source pixel (face-velocity check)
srcSub_mask = false(Nx, Ny);  srcSub_mask(srcSub) = true;
switch RUN_MODE
    case 'focus'
        sensor.mask   = focus_mask | srcSub_mask;
        sensor.record = {'p', 'u'};
    case 'maxmap'
        sensor.mask   = water_mask;
        sensor.record = {'p_max', 'p_min'};
        sensor.record_start_index = idxLast10;
    case 'onerun'
        sensor.mask   = focus_mask | srcSub_mask;
        sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
    case 'calibrate'
        sensor.mask   = focus_mask | srcSub_mask;
        sensor.record = {'p', 'u'};
    case 'stabtest'
        sensor.mask   = focus_mask | srcSub_mask;
        sensor.record = {'p', 'p_max_all'};
    otherwise
        sensor.mask   = focus_mask | srcSub_mask;
end
sensIdx = find(sensor.mask);

%% CHECKS
fprintf('\n================ GEOMETRY / MEDIUM CHECK ================\n');
fprintf('Grid: %d x %d, dx = %.3f mm; dt = %.4f ns; t_end = %.3f ms; Nt = %d; last 10 cycles = %d samples\n', ...
    Nx, Ny, dx*1e3, kgrid.dt*1e9, t(end)*1e3, Nt, n10);
fprintf('Rubber: alpha = %.1f dB/(MHz^2 cm), wavelength %.1f mm = %.0f points\n', ...
    alpha_rub, c_rub/f0*1e3, c_rub/f0/dx);
fprintf('Foam:   alpha = %.1f dB/(MHz^2 cm), wavelength %.2f mm = %.1f points\n', ...
    alpha_foam, c_foam/f0*1e3, c_foam/f0/dx);
fprintf('R2 = %.1f mm (foam inner), R1 = %.1f mm (rubber/foam), R_in = %.1f mm (steel)\n', R2*1e3, R1*1e3, R_in*1e3);

lineNeg = x_vec < 0;
nRubAx  = nnz(rub_mask(:, iyf)  & lineNeg);
% water voxels that touch both steel and rubber (= water gap in the layer)
nb = @(M) M | circshift(M,1,1) | circshift(M,-1,1) | circshift(M,1,2) | circshift(M,-1,2);
gap = waterOnly_mask & nb(steel_mask) & nb(rub_mask);
fprintf('Water voxels touching both steel and rubber: %d', nnz(gap));
if any(gap(:))
    fprintf(' at angles: %s deg (arc ends at %.1f / %.1f deg)', ...
        mat2str(round(mod(rad2deg(phi(gap)), 360)', 2)), phi_arr + 180 - halfWidth, phi_arr + 180 + halfWidth);
end
fprintf('\n');
% rubber thickness in the radial direction over the arc: r-range of rubber
% voxels in 1-deg sectors
angR = -halfWidth:halfWidth-1;
thR = zeros(size(angR));
dphiDeg = rad2deg(dphi);
for k = 1:numel(angR)
    s = rub_mask & dphiDeg >= angR(k) & dphiDeg < angR(k) + 1;
    if any(s(:)), thR(k) = (max(r(s)) - min(r(s)))/dx + 1; end   % stays 0 with NOLAYERS
end
fprintf('Rubber radial thickness per 1-deg sector [voxels]: min %.1f, median %.1f, max %.1f\n', ...
    min(thR), median(thR), max(thR));
nFoamAx = nnz(foam_mask(:, iyf) & lineNeg);
fprintf('Voxels across rubber (180 deg ray): %d (expected %d)\n', nRubAx,  round(t_rub/dx));
fprintf('Voxels across foam   (180 deg ray): %d (expected %d)\n', nFoamAx, round(t_foam/dx));
rR = r(rub_mask);  rF = r(foam_mask);
fprintf('Rubber r = %.2f ... %.2f mm | foam r = %.2f ... %.2f mm\n', ...
    min(rR)*1e3, max(rR)*1e3, min(rF)*1e3, max(rF)*1e3);
% along the arc: rubber/foam layer order on every 15 deg ray
rayAng = phi_arr + 180 + (-90:15:90);
okOrder = true;
for k = 1:numel(rayAng)
    xs = (R2 - dx:dx/4:R_in)*cosd(rayAng(k));  ys = (R2 - dx:dx/4:R_in)*sind(rayAng(k));
    [~, ia] = min(abs(x_vec - xs), [], 1);  [~, ib] = min(abs(y_vec - ys), [], 1);
    li = sub2ind([Nx Ny], ia, ib);
    lab = 1*foam_mask(li) + 2*rub_mask(li);
    lab = lab(lab > 0);
    if isempty(lab) || any(diff(lab) < 0), okOrder = false; end   % must be foam(1) then rubber(2)
end
fprintf('Layer order foam -> rubber -> steel along rays every 15 deg: %s\n', mat2str(okOrder));

dR = rad2deg(dphi(rub_mask));  dF = rad2deg(dphi(foam_mask));
fprintf('Rubber arc from mask: %.2f ... %.2f deg (half-widths %.2f / %.2f)\n', ...
    phi_arr + 180 + min(dR), phi_arr + 180 + max(dR), -min(dR), max(dR));
fprintf('Foam   arc from mask: %.2f ... %.2f deg (half-widths %.2f / %.2f)\n', ...
    phi_arr + 180 + min(dF), phi_arr + 180 + max(dF), -min(dF), max(dF));
srcAng = rad2deg(atan2(y_vec(iys), x_vec(ixs)));
fprintf('Transducer patches span %.2f ... %.2f deg -> gap to layers: %.2f deg each side\n', ...
    min(srcAng), max(srcAng), (phi_arr + 180 + min(dR)) - max(srcAng));

chg = false(Nx, Ny);
for k = 1:numel(fn), chg = chg | (medium.(fn{k}) ~= medium0.(fn{k})); end
fprintf('Rubber voxels %d, foam voxels %d, overlap %d\n', nnz(rub_mask), nnz(foam_mask), nnz(rub_mask & foam_mask));
fprintf('Changed voxels: %d | outside water: %d | steel: %d | source: %d | focus: %d | source-check sensors: %d\n', ...
    nnz(chg), nnz(chg & ~water_mask), nnz(chg & steel_mask), nnz(chg & source.u_mask), ...
    nnz(chg & focus_mask), nnz(chg & srcSub_mask));
fprintf('Wall: %.2f mm = %.1f cells (R_in %.1f, Rout %.2f mm) | outside: air c = %g m/s, rho = %g kg/m^3, %d voxels\n', ...
    wallThi*1e3, wallThi/dx, arrayRadius*1e3, Rout*1e3, air_cp, AIR_RHO, nnz(air_mask));
fprintf('Steel cells across the wall at 0/90/180 deg: %d / %d / %d\n', ...
    nnz(steel_mask(:, iyf) & x_vec > 0), nnz(steel_mask(ixf, :)' & y_vec > 0), nnz(steel_mask(:, iyf) & x_vec < 0));
fprintf('Source: %d pixels, u_mode = %s, amplitude %.5f m/s; velocity-check sensors: %d pixels\n', ...
    nSource, source.u_mode, v0, numel(srcSub));
fprintf('Memory: source.ux + source.uy = %.2f GB (single)\n', 2*nSource*Nt*4/1e9);

useGPU = false;
try
    g = gpuDevice;  useGPU = true;
    fprintf('GPU: %s -> DataCast gpuArray-single\n', g.Name);
catch
    fprintf('No usable CUDA GPU -> DataCast single (CPU)\n');
end
fprintf('=========================================================\n\n');

%% PLOT: material map (grey levels) with transducers and legend
% labels: 1 air, 2 water, 3 foam, 4 rubber, 5 steel, 6 transducer (source) pixels
matLab = zeros(Nx, Ny);
matLab(air_mask)        = 1;
matLab(waterOnly_mask)  = 2;
matLab(foam_mask)       = 3;
matLab(rub_mask)        = 4;
matLab(steel_mask)      = 5;
% transducers drawn over the full wall thickness (display only; the source
% layer in the model is the outer 1 mm of the wall, source.u_mask)
trWall = false(Nx, Ny);
for n = 1:numOfEl
    dTh = atan2(sin(thetaGrid - angles(n)), cos(thetaGrid - angles(n)));
    trWall = trWall | (steel_mask & (Rout*dTh).^2 <= (trDiam/2)^2);
end
matLab(trWall | source.u_mask) = 6;
matNames = {'air', 'water', ...
            sprintf('foam (%g mm)', t_foam*1e3), sprintf('rubber (%g mm)', t_rub*1e3), ...
            sprintf('steel (%g mm)', wallThi*1e3), 'transducers'};
greys = [0.97; 0.82; 0.64; 0.44; 0.22; 0.00] * [1 1 1];   % light -> dark

fig = figure('Color', 'w', 'Position', [100 60 900 820]);
ax = axes(fig);
imagesc(ax, x_vec*1e3, y_vec*1e3, matLab');
set(ax, 'YDir', 'normal', 'FontSize', 11); axis(ax, 'image'); hold(ax, 'on');
colormap(ax, greys); caxis(ax, [0.5 6.5]);
for n = 1:numOfEl
    text(ax, 1.07*xTr(n)*1e3, 1.07*yTr(n)*1e3, num2str(n), 'FontSize', 10, ...
         'FontWeight', 'bold', 'HorizontalAlignment', 'center');
end
% legend: one dummy patch per region (air, water, foam, rubber, steel, transducers)
hL = gobjects(1, 6);
for k = 1:6
    hL(k) = patch(ax, NaN, NaN, greys(k, :), 'EdgeColor', [0.3 0.3 0.3]);
end
legend(hL, matNames, 'Location', 'northeastoutside', 'FontSize', 11);
xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]');
title(ax, '2D model geometry', 'FontWeight', 'normal', 'FontSize', 13);
drawnow;
print(fig, fullfile(figDir, [outTag 'geometry_check.png']), '-dpng', '-r200');

if strcmp(RUN_MODE, 'geometry')
    fprintf('Geometry check done. Set RUN_MODE = ''focus'', ''maxmap'', ''onerun'' or ''peakfield'' to simulate.\n');
    return
end

%% SIMULATION
if useGPU, castType = 'gpuArray-single'; else, castType = 'single'; end
input_args = { ...
    'PlotSim', false, ...
    'RecordMovie', false, ...
    'DataCast', castType, ...
    'PMLInside', false, ...
    'PMLSize', 20, ...
    'PMLAlpha', 2 ...
};

%% PRESSURE FIELD AT THE MOMENT OF THE ABSOLUTE MAXIMUM ('peakfield' only)
if strcmp(RUN_MODE, 'peakfield')
    mapFile = fullfile(scriptDir, [outTag 'maxmap_onerun.mat']);
    if ~exist(mapFile, 'file')
        error('%s not found: run RUN_MODE = ''onerun'' with the same settings first.', mapFile);
    end
    Mp = load(mapFile, 'pMax', 'ixm', 'iym', 'calScale', 'x_vec');
    if numel(Mp.x_vec) ~= Nx || max(abs(Mp.x_vec(:) - x_vec)) > 1e-9
        error('%s was made on another grid.', mapFile);
    end
    ixm = Mp.ixm;  iym = Mp.iym;  pMax = Mp.pMax;
    if AMP == 1, pScale = Mp.calScale; else, pScale = 1; end   % same scaling as the map
    if useGPU && nSource*Nt > 2^31 - 1, solver = @pstdElastic2D_cpusrc; else, solver = @pstdElastic2D; end
    peak_mask = false(Nx, Ny);  peak_mask(ixm, iym) = true;
    dt = kgrid.dt;  NtFull = Nt;
    fprintf('Absolute maximum from the map: %.2f kPa at x = %.1f mm, y = %.1f mm\n', ...
        pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3);

    % ---- step 1: time of the maximum ----
    timeFile = fullfile(scriptDir, [outTag 'peaktime.mat']);
    haveTime = false;
    if exist(timeFile, 'file')
        Tp = load(timeFile);
        haveTime = Tp.ixm == ixm && Tp.iym == iym && Tp.NtFull == NtFull && ...
            abs(Tp.dt - dt) < 1e-15 && Tp.AMP == AMP && Tp.pMax == pMax;
    end
    if haveTime
        itPeak = Tp.itPeak;  p_peak = Tp.p_peak;
        fprintf('Step 1 skipped: time of the maximum taken from %s\n', timeFile);
    else
        fprintf('Step 1: full run, p(t) at the point of the maximum\n');
        sensor = struct('mask', peak_mask);
        sensor.record = {'p'};
        tic;
        sd = solver(kgrid, medium, source, sensor, input_args{:});
        fprintf('Step 1 simulation time: %.1f min\n', toc/60);
        p_peak = pScale * double(gather(sd.p(1, :)));
        if any(~isfinite(p_peak)), error('Simulation unstable: p at the peak point contains NaN/Inf.'); end
        [~, itPeak] = max(abs(p_peak));
        save(timeFile, 'itPeak', 'p_peak', 't', 'dt', 'NtFull', 'ixm', 'iym', 'pMax', 'AMP', 'pScale');
    end
    tPeak = t(itPeak);
    fprintf('Maximum at t = %.5f ms (step %d of %d): p = %+.2f kPa, |p| / map value = %.4f (should be 1)\n', ...
        tPeak*1e3, itPeak, NtFull, p_peak(itPeak)/1e3, abs(p_peak(itPeak))/pMax);
    if abs(abs(p_peak(itPeak))/pMax - 1) > 0.01
        warning('p(t) differs from the map by more than 1 %%: was the map made with other settings?');
    end

    % ---- step 2: same run, stopped at the time step of the maximum ----
    fprintf('Step 2: run up to %.5f ms, whole field saved at the last step\n', tPeak*1e3);
    kgrid.setTime(itPeak, dt);
    source.ux = source.ux(:, 1:itPeak);
    source.uy = source.uy(:, 1:itPeak);
    sensor = struct('mask', peak_mask);
    sensor.record = {'p', 'p_final'};
    tic;
    sd = solver(kgrid, medium, source, sensor, input_args{:});
    fprintf('Step 2 simulation time: %.1f min\n', toc/60);
    pField = pScale * double(gather(sd.p_final));      % signed pressure, full domain [Pa]
    if any(~isfinite(pField(:))), error('Simulation unstable: p_final contains NaN/Inf.'); end
    fprintf('Field at the point of the maximum: %+.2f kPa (step 1: %+.2f kPa)\n', ...
        pField(ixm, iym)/1e3, p_peak(itPeak)/1e3);
    save(fullfile(scriptDir, [outTag 'peakfield.mat']), 'pField', 'tPeak', 'itPeak', 'dt', ...
        'p_peak', 't', 'ixm', 'iym', 'pMax', 'AMP', 'pScale', 'x_vec', 'y_vec', ...
        'waterOnly_mask', 'rub_mask', 'foam_mask', 'steel_mask', '-v7.3');

    % field in water: blue = negative, white = 0, red = positive; not water = grey
    Pf = pField;  Pf(~waterOnly_mask) = nan;
    figure('Color', 'w', 'Position', [100 100 860 720]);
    imagesc(x_vec*1e3, y_vec*1e3, Pf'/1e3, 'AlphaData', ~isnan(Pf'));
    set(gca, 'YDir', 'normal', 'Color', [0.75 0.75 0.75]); axis image; hold on;
    up = linspace(0, 1, 128)';
    colormap(gca, [up, up, ones(128, 1); ones(128, 1), flipud(up), flipud(up)]);
    clim([-1 1]*max(abs(Pf(:)), [], 'omitnan')/1e3);
    th = linspace(0, 2*pi, 721);  Rw = (arrayRadius + wallThi/2)*1e3;
    hW = plot(Rw*cos(th), Rw*sin(th), 'k--', 'LineWidth', 1.5);
    legend(hW, 'vessel wall', 'Location', 'northeast');
    xlabel('x [mm]'); ylabel('y [mm]');
    title({'Acoustic pressure at the moment of the absolute maximum', ...
        sprintf('t = %.4f ms, f = %g kHz (2D model)', tPeak*1e3, f0/1e3)});
    cb = colorbar;  title(cb, 'kPa');
    print(gcf, fullfile(figDir, [outTag 'peakfield.png']), '-dpng', '-r200');

    % pressure over time at the point of the maximum
    figure('Color', 'w', 'Position', [100 100 1000 400]);
    plot(t*1e3, p_peak/1e3, 'Color', [0.4 0.4 0.4]); hold on; grid on;
    plot(tPeak*1e3, p_peak(itPeak)/1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
    xlabel('Time [ms]'); ylabel('p [kPa]');
    title(sprintf('Pressure at x = %.1f mm, y = %.1f mm; maximum at t = %.4f ms', ...
        x_vec(ixm)*1e3, y_vec(iym)*1e3, tPeak*1e3));
    print(gcf, fullfile(figDir, [outTag 'peaktime.png']), '-dpng', '-r130');
    return
end

tic;
if useGPU && nSource*Nt > 2^31 - 1
    % source signals larger than the GPU's per-array limit (2^31 elements):
    % patched solver (k-Wave folder, copy in modified_kwave_solvers\) keeps them on the host
    fprintf('source.ux: %d x %d = %.2g elements > 2^31 -> pstdElastic2D_cpusrc (signals in host memory)\n', nSource, Nt, nSource*Nt);
    sensor_data = pstdElastic2D_cpusrc(kgrid, medium, source, sensor, input_args{:});
else
    sensor_data = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
end
fprintf('Simulation time: %.1f min\n', toc/60);
f = fieldnames(sensor_data);
for k = 1:numel(f), sensor_data.(f{k}) = gather(sensor_data.(f{k})); end

if strcmp(RUN_MODE, 'stabtest')
    pm = double(sensor_data.p_max_all);
    bad = ~isfinite(pm) | abs(pm) > 1e3*median(abs(pm(water_mask)), 'omitnan');
    pf = double(sensor_data.p);
    iBad = find(any(~isfinite(pf), 1), 1);
    fprintf('\nSTABTEST (CFL %.4f, %d steps, %.3f ms): non-finite / >1000x median p_max cells: %d\n', CFL, Nt, t(end)*1e3, nnz(bad));
    if any(bad(:))
        regs = {'water only', waterOnly_mask; 'rubber', rub_mask; 'foam', foam_mask; 'steel', steel_mask; 'air', air_mask};
        for k = 1:size(regs, 1), fprintf('  in %-10s %d\n', regs{k,1}, nnz(bad & regs{k,2})); end
    end
    if isempty(iBad), fprintf('  sensor p finite for the whole test -> STABLE (for %.3f ms)\n', t(end)*1e3);
    else, fprintf('  sensor p first non-finite at step %d (t = %.4f ms) -> UNSTABLE\n', iBad, t(iBad)*1e3); end
    fprintf('  max |p_max| in water only: %.4g Pa\n', max(abs(pm(waterOnly_mask & isfinite(pm)))));
    return
end
% stability check: stop before any post-processing if the run blew up
for k = 1:numel(f)
    if any(~isfinite(sensor_data.(f{k})(:)))
        error('Simulation unstable: sensor_data.%s contains NaN/Inf.', f{k});
    end
end

calScale = 1;   % post-scaling factor: 1 when the input was pre-scaled (or in 'maxmap')
%% FACE VELOCITY (per cycle, every sampled source pixel) + calibration / check
if any(strcmp(RUN_MODE, {'focus', 'onerun', 'calibrate'}))
    [~, focusRow] = ismember(sub2ind([Nx Ny], ixf, iyf), sensIdx);
    [~, subRows]  = ismember(srcSub, sensIdx);
    nxSub = nxS(1:10:end);  nySub = nyS(1:10:end);
    un = double(sensor_data.ux(subRows, :)).*nxSub + double(sensor_data.uy(subRows, :)).*nySub;
    T0 = 1/f0;  nC = floor(t(end)/T0 + 1e-6);
    Aun_cyc = zeros(size(un, 1), nC);  tc_u = ((1:nC) - 0.5)*T0;
    for k = 1:nC
        idc = t >= (k-1)*T0 & t < k*T0;
        Aun_cyc(:, k) = fitAmp(un(:, idc), t(idc), 2*pi*f0);
    end
    selFB = tc_u >= FB_WIN(1) & tc_u <= FB_WIN(2);            % first burst
    Afb = mean(Aun_cyc(:, selFB), 'all');
    fprintf('\nFace velocity, first burst %.3f-%.3f ms (%d cycles, %d sampled pixels): %.5f m/s (input amplitude %.5f m/s, AMP = %.5f)\n', ...
        FB_WIN*1e3, nnz(selFB), numel(srcSub), Afb, AMP*v0, AMP);
    fprintf('  cycle-to-cycle variation %.1f %%, per-pixel range %.4f ... %.4f m/s\n', ...
        100*std(mean(Aun_cyc(:, selFB), 1))/Afb, min(mean(Aun_cyc(:, selFB), 2)), max(mean(Aun_cyc(:, selFB), 2)));

    if strcmp(RUN_MODE, 'calibrate')
        calFB = AMP * v0 / Afb;          % input factor that gives face velocity v0 in the first burst
        save(calFile, 'calFB', 'Afb', 'AMP', 'v0', 'dx', 'AIR_RHO', 'FB_WIN', 'Aun_cyc', 'tc_u');
        fprintf('CALIBRATION: AMP = %.5f (face velocity per unit input = %.2f) saved to %s\n', calFB, Afb/(AMP*v0), calFile);
        return
    end
    if AMP == 1
        calScale = v0 / Afb;             % no calibration file: post-scale with the first burst
        fprintf('  NOT pre-scaled -> post-scaling with first burst: calScale = %.5f\n', calScale);
    else
        fprintf('  pre-scaled: first-burst face velocity / target v0 = %.3f (should be ~1); no post-scaling\n', Afb/v0);
    end
    win = idxLast10:Nt;
    Aun = fitAmp(un(:, win), t(win), 2*pi*f0);
    fprintf('  last 10 cycles: %.5f m/s (%.2f x target; changes with the echoes)\n', mean(Aun)*calScale, mean(Aun)*calScale/v0);

    p_focus = calScale * double(sensor_data.p(focusRow, :));

    env = envelope_per_cycle(p_focus, t, f0);
    last10 = env.a(end-9:end);
    change = (last10(end) - last10(1)) / last10(end);
    fprintf('\nFocus envelope, last 10 cycles: %.2f -> %.2f kPa, change = %+.2f %% (min %.2f, max %.2f kPa)\n', ...
        last10(1)/1e3, last10(end)/1e3, 100*change, min(last10)/1e3, max(last10)/1e3);
    fprintf('Focus peak |p| (full run): %.2f kPa at t = %.3f ms\n', ...
        max(abs(p_focus))/1e3, t(find(abs(p_focus) == max(abs(p_focus)), 1))*1e3);

    figure('Color', 'w', 'Position', [100 100 1000 650]);
    subplot(2,1,1);
    plot(t*1e3, p_focus/1e3, 'Color', [0.6 0.6 0.6]); hold on; grid on;
    plot(env.tc*1e3, env.a/1e3, 'r.-', 'LineWidth', 1.2);
    xlabel('Time [ms]'); ylabel('p [kPa]');
    title('Pressure at focus (grey) and per-cycle amplitude (red)');
    subplot(2,1,2);
    plot(env.tc*1e3, env.a/1e3, 'r.-'); hold on; grid on;
    xline(t(idxLast10)*1e3, 'k--', 'last 10 cycles');
    xlabel('Time [ms]'); ylabel('Envelope [kPa]');
    title(sprintf('Focus envelope; change over last 10 cycles = %+.2f %%', 100*change));
    print(gcf, fullfile(figDir, [outTag 'envelope_' RUN_MODE '.png']), '-dpng', '-r130');

    elSub = zeros(numel(srcSub), 1);   % element number of every sampled source pixel
    for n = 1:numOfEl
        elSub(ismember(srcSub, find(patch_masks{n}))) = n;
    end
    fprintf('\nFace velocity per cycle (mean over sampled pixels), every 10th cycle [m/s]:\n');
    fprintf('  %s\n', mat2str(round(mean(Aun_cyc(:, 1:10:end), 1), 3)));

    figure('Color', 'w', 'Position', [100 100 1000 700]);
    subplot(2,1,1);
    plot(t(1:4:end)*1e3, calScale*un(1:20:end, 1:4:end)'); grid on;
    xlabel('Time [ms]'); ylabel('u_n [m/s]');
    title('Normal face velocity, every 20th sampled source pixel');
    subplot(2,1,2);
    elMean = zeros(numOfEl, nC);
    for n = 1:numOfEl, elMean(n, :) = mean(Aun_cyc(elSub == n, :), 1); end
    plot(tc_u*1e3, calScale*elMean, '.-'); hold on; grid on;
    plot(tc_u*1e3, calScale*mean(Aun_cyc, 1), 'k-', 'LineWidth', 2);
    yline(v0, 'k--', 'target v_0');
    xlabel('Time [ms]'); ylabel('Amplitude [m/s]');
    legend([compose('element %d', 1:numOfEl), {'mean'}], 'Location', 'eastoutside');
    title('Per-cycle face velocity amplitude per element');
    print(gcf, fullfile(figDir, [outTag 'facevel_' RUN_MODE '.png']), '-dpng', '-r130');

    % particle velocity at the focus over the whole run (scaled like p)
    ux_focus = calScale * double(sensor_data.ux(focusRow, :));
    uy_focus = calScale * double(sensor_data.uy(focusRow, :));
    envUx = envelope_per_cycle(ux_focus, t, f0);   % fit at f0 per component
    envUy = envelope_per_cycle(uy_focus, t, f0);
    envU  = struct('a', hypot(envUx.a, envUy.a), 'tc', envUx.tc);
    fprintf('Focus particle velocity: peak |u| = %.4f m/s at t = %.3f ms; last cycle amplitude %.4f m/s (plane-wave p/(rho c) = %.4f m/s)\n', ...
        max(hypot(ux_focus, uy_focus)), t(find(hypot(ux_focus, uy_focus) == max(hypot(ux_focus, uy_focus)), 1))*1e3, ...
        envU.a(end), env.a(end)/(1000*1500));
    figure('Color', 'w', 'Position', [100 100 1000 650]);
    subplot(2,1,1);
    plot(t*1e3, ux_focus, 'b'); hold on; grid on;
    plot(t*1e3, uy_focus, 'r');
    xlabel('Time [ms]'); ylabel('u [m/s]'); legend({'u_x', 'u_y'}, 'Location', 'northwest');
    title('Particle velocity at the focus');
    subplot(2,1,2);
    plot(envU.tc*1e3, envU.a, 'k.-', 'LineWidth', 1.2); hold on; grid on;
    plot(envUx.tc*1e3, envUx.a, 'b.-');  plot(envUy.tc*1e3, envUy.a, 'r.-');
    legend({'\surd(A_x^2+A_y^2)', 'A_x', 'A_y'}, 'Location', 'northwest');
    xlabel('Time [ms]'); ylabel('Per-cycle amplitude [m/s]');
    title('Particle velocity amplitude at the focus, per cycle');
    print(gcf, fullfile(figDir, [outTag 'focusvel_' RUN_MODE '.png']), '-dpng', '-r130');

    save(fullfile(scriptDir, [outTag 'focus_' RUN_MODE '.mat']), ...
         'p_focus', 'ux_focus', 'uy_focus', 't', 'env', 'envU', 'change', 'Aun', 'v0', 'calScale', 'AMP', 'Afb', 'dx', ...
         'Aun_cyc', 'tc_u', 'elSub', 'srcSub', '-v7.3');   % no full source time series (was ~300 MB)
end

%% MAX |p| MAP (water only)
if any(strcmp(RUN_MODE, {'maxmap', 'onerun'}))
    Pabs2D = nan(Nx, Ny);
    if strcmp(RUN_MODE, 'maxmap')
        PabsVec = max(abs(double(sensor_data.p_max(:))), abs(double(sensor_data.p_min(:))));
        Pabs2D(water_mask) = PabsVec;           % mask order = MATLAB linear order
        winStr = sprintf('last 10 cycles (%.3f-%.3f ms)', t(idxLast10)*1e3, t(end)*1e3);
    else
        Pabs = max(abs(double(sensor_data.p_max_all)), abs(double(sensor_data.p_min_all)));
        Pabs2D(water_mask) = Pabs(water_mask);
        winStr = 'whole run';
    end
    Pabs2D = calScale * Pabs2D;
    if calScale == 1 && AMP == 1
        fprintf('\nmax |p| map NOT scaled (no calibration file, no face velocity recorded): raw values for input %.5f m/s\n', v0);
    end
    Pw = Pabs2D;  Pw(~waterOnly_mask) = nan;
    [pMax, iMax] = max(Pw(:), [], 'omitnan');
    [ixm, iym] = ind2sub([Nx Ny], iMax);
    fprintf('\nMax |p| (water only, %s): %.2f kPa at x = %.1f mm, y = %.1f mm (r = %.1f mm)\n', ...
        winStr, pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3, hypot(x_vec(ixm), y_vec(iym))*1e3);
    fprintf('Max |p| at the focus node (%s): %.2f kPa\n', winStr, Pabs2D(ixf, iyf)/1e3);

    figure('Color', 'w');
    imagesc(x_vec*1e3, y_vec*1e3, Pw'/1e3);
    set(gca, 'YDir', 'normal'); axis image; hold on;
    if strcmp(RUN_MODE, 'maxmap')          % onerun: clean field, no marker at the max
        plot(x_vec(ixm)*1e3, y_vec(iym)*1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
    end
    xlabel('x [mm]'); ylabel('y [mm]');
    title(['max |p| [kPa], water only, ' winStr]);
    colormap(gray); colorbar;
    print(gcf, fullfile(figDir, [outTag 'pmax_water_' RUN_MODE '.png']), '-dpng', '-r130');

    % ---- FULL-domain map (onerun only: p_max_all covers the whole grid) ----
    if strcmp(RUN_MODE, 'onerun')
        PabsFull = calScale * Pabs;                    % unmasked, scaled
        outside_mask = air_mask;                       % air outside the vessel
        regions = {'water inside', waterOnly_mask; 'rubber', rub_mask; 'foam', foam_mask; ...
                   'steel', steel_mask; 'air outside', outside_mask; 'source pixels', source.u_mask};
        fprintf('\nMax |p| per region (whole run, scaled):\n');
        for k = 1:size(regions, 1)
            [pk, ik] = max(PabsFull(:) .* regions{k,2}(:));
            [a1, b1] = ind2sub([Nx Ny], ik);
            fprintf('  %-14s %10.2f kPa at x = %6.1f mm, y = %6.1f mm (r = %.1f mm)\n', regions{k,1}, ...
                pk/1e3, x_vec(a1)*1e3, y_vec(b1)*1e3, hypot(x_vec(a1), y_vec(b1))*1e3);
        end

        figure('Color', 'w', 'Position', [50 50 1500 650]);
        % left: everything except steel, log colour scale
        subplot(1,2,1);
        Pns = PabsFull;  Pns(steel_mask) = nan;
        imagesc(x_vec*1e3, y_vec*1e3, log10(Pns'/1e3));
        set(gca, 'YDir', 'normal', 'Color', [0.5 0.5 0.5]); axis image; hold on;
        set(findobj(gca, 'Type', 'image'), 'AlphaData', ~isnan(Pns'));
        colormap(gca, hot); cb = colorbar; cb.Label.String = 'log_{10}(max |p| [kPa])';
        contour(x_vec*1e3, y_vec*1e3, double(rub_mask | foam_mask)', [0.5 0.5], 'c', 'LineWidth', 0.8);
        xlabel('x [mm]'); ylabel('y [mm]');
        title('max |p|, whole run: water + rubber + foam + air (steel grey, cyan = layers)');
        % right: steel only, max over the wall thickness vs angle (the wall is
        % too thin to read as an image at full-domain scale)
        subplot(1,2,2);
        angS = mod(atan2d(Yxy(steel_mask), Xxy(steel_mask)) + 180, 360) - 180;   % -180..180
        bins = -180:1:180;
        [~, ~, ib] = histcounts(angS, bins);
        PsAng = accumarray(ib, PabsFull(steel_mask), [numel(bins)-1 1], @max, nan);
        plot(bins(1:end-1) + 0.5, PsAng/1e6, 'b-', 'LineWidth', 1.2); hold on; grid on;
        yl = ylim;
        patch([min(srcAng) max(srcAng) max(srcAng) min(srcAng)], [yl(1) yl(1) yl(2) yl(2)], ...
              'r', 'FaceAlpha', 0.08, 'EdgeColor', 'none');
        % absorber arc ends (arc covers |angle| >= 180 - halfWidth around phi_arr)
        xline(phi_arr + 180 - halfWidth, 'c--', 'absorber \rightarrow');
        xline(phi_arr - 180 + halfWidth, 'c--', '\leftarrow absorber');
        xlim([-180 180]); ylim(yl);
        xlabel('Angle [deg]  (0 = array centre, \pm180 = opposite wall)'); ylabel('max |p| in steel [MPa]');
        title('steel: max |p| = -(\sigma_{xx}+\sigma_{yy})/2 over the wall thickness, whole run');
        legend({'steel', 'transducers'}, 'Location', 'north');
        print(gcf, fullfile(figDir, [outTag 'pmax_full_' RUN_MODE '.png']), '-dpng', '-r130');

        save(fullfile(scriptDir, [outTag 'maxmap_' RUN_MODE '.mat']), ...
             'PabsFull', 'Pabs2D', 'pMax', 'ixm', 'iym', 'winStr', 'calScale', ...
             'waterOnly_mask', 'rub_mask', 'foam_mask', 'steel_mask', 'outside_mask', 'x_vec', 'y_vec', '-v7.3');
    else
        save(fullfile(scriptDir, [outTag 'maxmap_' RUN_MODE '.mat']), ...
             'Pabs2D', 'pMax', 'ixm', 'iym', 'winStr', 'calScale', '-v7.3');
    end
end

%% ---------------- local functions ----------------
function A = fitAmp(s, tt, w)
% amplitude of the w-component of every row of s (least squares, with offset)
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
c = M \ s.';
A = hypot(c(1, :), c(2, :)).';
end

function env = envelope_per_cycle(p, t, f0)
% amplitude of p at f0 in every full cycle
T = 1/f0;  nC = floor(t(end)/T + 1e-6);
a = zeros(1, nC);  tc = zeros(1, nC);
for k = 1:nC
    idx = t >= (k-1)*T & t < k*T;
    a(k)  = fitAmp(p(idx), t(idx), 2*pi*f0);
    tc(k) = (k - 0.5)*T;
end
env = struct('a', a, 'tc', tc);
end
