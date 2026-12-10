% case2_elastic_311_foam.m
% Copy of case2_elastic_311.m with a 13 mm EPDM foam layer on the wall arc
% opposite the transducers (2D horizontal plane, no floor).
%
% RUN_MODE (set it before calling the script, it survives the clear below):
%   'geometry'  - build the model, run the checks, plot medium.density. No simulation.
%   'calibrate' - 20-cycle run at the target input amplitude; records u at the
%                 source points and computes the input scaling so that the
%                 recorded normal velocity amplitude = v_target. Saves
%                 foam_calibration.mat. (Also records p at the focus and
%                 p_max_all/p_min_all, so its pressures can be scaled linearly.)
%   'full'      - full run (original duration) with the calibrated input.
%
% Changes vs case2_elastic_311.m:
%   - Nx = Ny = 1040, dx = dy = 0.5e-3 (same 520 mm domain)
%   - grid-point definitions converted to metres:
%       radGrid / gridTrRad (grid points)   -> removed, positions in metres
%       x_pos, y_pos (cx + radGrid*cos ...)  -> xTr, yTr = Rout*cos/sin(angles) [m]
%       focus_x = cx, focus_y = cy          -> focus_xy = [0 0] m (nearest node)
%       R(n) from grid offsets * dx          -> hypot(xTr - focus_x, yTr - focus_y) [m]
%       source layer Rxy >= Rout - dx        -> Rxy >= Rout - srcThi, srcThi = 1e-3 m
%                                               (same 1 mm physical layer as at dx = 1 mm)
%   - EPDM foam layer (lossy fluid, no shear) on the arc opposite the array
%   - dt recomputed by makeTime for the new dx
%   - source amplitude scaled by the calibration factor (additive u_mode)
%   - sensor: focus time series + p_max_all / p_min_all

clearvars -except RUN_MODE
if ~exist('RUN_MODE', 'var') || isempty(RUN_MODE), RUN_MODE = 'geometry'; end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');   % PNG figures go here
if ~exist(figDir, 'dir'), mkdir(figDir); end
calFile   = fullfile(scriptDir, 'foam_calibration.mat');
fprintf('RUN_MODE = %s\n', RUN_MODE);

%% GRID
Nx = 1040;
Ny = 1040;
dx = 0.5e-3;
dy = 0.5e-3;

% Previous grid: Nx = Ny = 520, dx = dy = 1e-3

kgrid = kWaveGrid(Nx, dx, Ny, dy);
cx = floor(Nx/2) + 1;    % index of x = 0 (kept for reference only)
cy = floor(Ny/2) + 1;

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 8;
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diametr of transduser
potDiam = 0.45;

arrayRadius = potDiam / 2;
% gridTrRad = round((trDiam/2)/dx);   % grid points -> not used, removed
% radGrid   = round(arrayRadius / dx); % grid points -> replaced by metres below

%% STEEL POT GEOMETRY
wallThi = 0.0017;
wallThi = wallThi * 2; % double wall thickness for better grid (as in case2_elastic_311.m)
Rout = arrayRadius + wallThi;

% Physical coordinates
x_vec = kgrid.x_vec(:);
y_vec = kgrid.y_vec(:);
[Xxy, Yxy] = ndgrid(x_vec, y_vec);
Rxy = hypot(Xxy, Yxy);

inner_mask = Rxy <= arrayRadius;          % interior (water, foam goes in here)
outer_mask = Rxy <= Rout;
steel_mask = outer_mask & ~inner_mask;    % steel wall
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

%% ARC GEOMETRY (transducer angles)
arcSize    = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles     = deg2rad(angles_deg);

%% EPDM FOAM LAYER (lossy fluid, no shear)
t_foam   = 13e-3;    % thickness [m]
rho_foam = 93.04;    % [kg/m^3]
c_foam   = 60;       % [m/s]
eta_foam = 0.1;      % loss factor
f0       = freq;
alpha_Np   = 2*pi*f0*eta_foam/(2*c_foam);                    % ~209 Np/m
alpha_foam = 20*log10(exp(1))*alpha_Np/100/(f0/1e6)^2;       % ~11370 dB/(MHz^2 cm)

xc = 0; yc = 0;                  % array / pot centre [m]
R_in    = arrayRadius;           % inner wall radius [m]
phi_arr = mean(angles_deg);      % array centre angle [deg]
foamHalfWidth = 97;              % [deg]

% expand scalar fields to arrays (no-op here, they are already arrays)
fn = {'sound_speed_compression', 'sound_speed_shear', 'density', ...
      'alpha_coeff_compression', 'alpha_coeff_shear'};
for k = 1:numel(fn)
    if ~isfield(medium, fn{k}), medium.(fn{k}) = 0; end
    if isscalar(medium.(fn{k})), medium.(fn{k}) = medium.(fn{k}) * ones(Nx, Ny); end
end
medium0 = medium;                % copy before foam, for the checks

[X, Y] = ndgrid(kgrid.x_vec, kgrid.y_vec);
r    = hypot(X - xc, Y - yc);
phi  = atan2(Y - yc, X - xc);
dphi = angle(exp(1i*(phi - deg2rad(phi_arr + 180))));
foam_mask = (r >= R_in - t_foam) & (r < R_in) & abs(dphi) <= deg2rad(foamHalfWidth) & water_mask;

medium.sound_speed_compression(foam_mask) = c_foam;
medium.sound_speed_shear(foam_mask)       = 0;
medium.density(foam_mask)                 = rho_foam;
medium.alpha_coeff_compression(foam_mask) = alpha_foam;
medium.alpha_coeff_shear(foam_mask)       = 0;

%% TIME ARRAY
t_end_orig = 0.5e-3;                         % original duration (= 20 cycles)
switch RUN_MODE
    case 'calibrate', t_end = 20/f0;         % ~20 cycles
    otherwise,        t_end = t_end_orig;
end
kgrid.makeTime(max(medium.sound_speed_compression(:)), [], t_end);

% transducer centres in metres (replaces x_pos/y_pos in grid points)
xTr = Rout*cos(angles);
yTr = Rout*sin(angles);

%% ARC-SHAPED TRANSDUCER SOURCE MASKS
thetaGrid = atan2(Yxy, Xxy);
srcThi = 1e-3;                                         % physical source-layer thickness [m]
outerSurfaceMask = steel_mask & (Rxy >= Rout - srcThi);

patch_masks = cell(1, numOfEl);
source.u_mask = false(Nx, Ny);
for n = 1:numOfEl
   dTheta = atan2(sin(thetaGrid - angles(n)), cos(thetaGrid - angles(n)));
   u = Rout*dTheta;                                    % tangential distance on the wall
   patch_masks{n} = outerSurfaceMask & (u.^2 <= (trDiam/2)^2);
   source.u_mask = source.u_mask | patch_masks{n};
end

%% FOCUS (metres instead of cx, cy)
focus_xy = [0 0];
[~, ixf] = min(abs(x_vec - focus_xy(1)));
[~, iyf] = min(abs(y_vec - focus_xy(2)));
focus_mask = false(Nx, Ny);
focus_mask(ixf, iyf) = true;

R = hypot(xTr - focus_xy(1), yTr - focus_xy(2));       % transducer-focus distance [m]

%% SOURCE SIGNAL
wallDispAmp = 4.3814e-7;               % COMSOL calibrated face displacement d0 [m]
v_target = 2*pi*freq*wallDispAmp;      % target face velocity amplitude (0.1101 m/s)
fprintf('Target face velocity amplitude: %.5f m/s (d0 = %.4e m)\n', v_target, wallDispAmp);

calScale = 1;
if strcmp(RUN_MODE, 'full')
    if ~exist(calFile, 'file')
        error('Run RUN_MODE = ''calibrate'' first (no %s).', calFile);
    end
    C = load(calFile);
    if abs(C.dx - dx) > eps || abs(C.v_target - v_target) > 1e-9
        error('Calibration file was made for a different dx or v_target.');
    end
    calScale = C.calScale;
end
v_in = calScale * v_target;            % amplitude passed to k-Wave (additive mode)
fprintf('Input velocity amplitude (source.ux/uy): %.5f m/s (scale %.5f)\n', v_in, calScale);

t  = kgrid.t_array;
Nt = numel(t);
sourceSig = single(v_in * sin(2*pi*freq*t));

%% SOURCE VELOCITY ASSIGNMENT (local inward normal, all elements in phase)
source_pixels = find(source.u_mask);
nSource = numel(source_pixels);
source.ux = zeros(nSource, Nt, 'single');
source.uy = zeros(nSource, Nt, 'single');
[ixs, iys] = ind2sub([Nx, Ny], source_pixels);
rS  = hypot(x_vec(ixs), y_vec(iys));
nxS = -x_vec(ixs) ./ rS;              % inward normal at every source pixel
nyS = -y_vec(iys) ./ rS;
source.ux = single(nxS) * sourceSig;
source.uy = single(nyS) * sourceSig;
elOfPix = zeros(nSource, 1);           % element number of each source pixel
for n = 1:numOfEl
    [~, loc] = ismember(find(patch_masks{n}), source_pixels);
    elOfPix(loc) = n;
end

%% SENSOR
sensor.mask = focus_mask;
sensor.record = {'p', 'p_max_all', 'p_min_all'};
if strcmp(RUN_MODE, 'calibrate')
    sensor.mask = focus_mask | source.u_mask;
    sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
end
sensIdx = find(sensor.mask);
[~, srcRows]  = ismember(source_pixels, sensIdx);
[~, focusRow] = ismember(sub2ind([Nx, Ny], ixf, iyf), sensIdx);

%% CHECKS
fprintf('\n================ GEOMETRY / MEDIUM CHECK ================\n');
fprintf('Grid: %d x %d, dx = %.3f mm, domain %.1f x %.1f mm\n', Nx, Ny, dx*1e3, Nx*dx*1e3, Ny*dy*1e3);

% dt: new vs old grid
kgOld = kWaveGrid(520, 1e-3, 520, 1e-3);
kgOld.makeTime(max(medium.sound_speed_compression(:)), [], t_end_orig);
fprintf('dt: new = %.4f ns (Nt = %d for t_end = %.3f ms) | old (dx = 1 mm) = %.4f ns (Nt = %d)\n', ...
    kgrid.dt*1e9, Nt, t(end)*1e3, kgOld.dt*1e9, numel(kgOld.t_array));

% foam parameters
fprintf('Foam: alpha_Np = %.2f Np/m, alpha_coeff = %.1f dB/(MHz^2 cm), wavelength = %.2f mm = %.1f points\n', ...
    alpha_Np, alpha_foam, c_foam/f0*1e3, c_foam/f0/dx);
fprintf('Foam voxels: %d\n', nnz(foam_mask));

% voxels across the foam
lineNeg = foam_mask(:, iyf) & (x_vec < 0);          % along y = 0, x < 0 (arc centre, 180 deg)
fprintf('Voxels across foam along 180 deg ray (y = 0): %d (expected %d)\n', ...
    nnz(lineNeg), round(t_foam/dx));
rF = r(foam_mask);
fprintf('Radial extent of foam: r = %.2f ... %.2f mm -> %.1f voxels\n', ...
    min(rF)*1e3, max(rF)*1e3, (max(rF) - min(rF))/dx + 1);
% count along several rays in the arc (nearest-node sampling every dx/4)
rayAng = phi_arr + 180 + (-90:15:90);
rs = (R_in - t_foam - 2*dx):dx/4:R_in;
nAcross = zeros(size(rayAng));
for k = 1:numel(rayAng)
    xs = rs*cosd(rayAng(k));  ys = rs*sind(rayAng(k));
    [~, ia] = min(abs(x_vec - xs), [], 1);
    [~, ib] = min(abs(y_vec - ys), [], 1);
    nAcross(k) = numel(unique(sub2ind([Nx Ny], ia(foam_mask(sub2ind([Nx Ny], ia, ib))), ...
                                             ib(foam_mask(sub2ind([Nx Ny], ia, ib))))));
end
fprintf('Distinct foam voxels crossed by rays at '); fprintf('%g ', rayAng); fprintf('deg:\n  ');
fprintf('%d ', nAcross); fprintf('\n');

% arc angles from the mask
dF = rad2deg(dphi(foam_mask));
fprintf('Foam arc from mask: %.2f ... %.2f deg (centre %.1f deg, half-widths %.2f / %.2f deg)\n', ...
    phi_arr + 180 + min(dF), phi_arr + 180 + max(dF), phi_arr + 180, -min(dF), max(dF));
% transducer patch angular extent
srcAng = rad2deg(atan2(y_vec(iys), x_vec(ixs)));
fprintf('Transducer patches span %.2f ... %.2f deg -> gap to foam: %.2f deg each side\n', ...
    min(srcAng), max(srcAng), (phi_arr + 180 + min(dF)) - max(srcAng));

% nothing outside water changed; steel/source/sensor untouched
chg = false(Nx, Ny);
for k = 1:numel(fn)
    chg = chg | (medium.(fn{k}) ~= medium0.(fn{k}));
end
sensFocus = focus_mask;  sensCal = focus_mask | source.u_mask;
fprintf('Changed voxels: %d (foam voxels %d) | outside water: %d | steel: %d | source: %d | focus sensor: %d | calibration sensors: %d\n', ...
    nnz(chg), nnz(foam_mask), nnz(chg & ~water_mask), nnz(chg & steel_mask), ...
    nnz(chg & source.u_mask), nnz(chg & sensFocus), nnz(chg & sensCal));
fprintf('Source pixels: %d (%d per element on average), source layer %.1f mm = %d cells\n', ...
    nSource, round(nSource/numOfEl), srcThi*1e3, round(srcThi/dx));
fprintf('Focus node: (%.3f, %.3f) mm, medium there: c = %g m/s\n', ...
    x_vec(ixf)*1e3, y_vec(iyf)*1e3, medium.sound_speed_compression(ixf, iyf));
fprintf('Wall thickness: %.2f mm = %.1f cells\n', wallThi*1e3, wallThi/dx);
fprintf('=========================================================\n\n');

%% PLOT: medium.density (log scale) with transducers marked
fig = figure('Color', 'w', 'Position', [100 100 1300 600]);
for sp = 1:2
    subplot(1, 2, sp);
    imagesc(x_vec*1e3, y_vec*1e3, log10(medium.density)');
    set(gca, 'YDir', 'normal'); axis image; hold on;
    colormap(gca, parula); caxis([1.9 4]);
    cb = colorbar; cb.Label.String = 'log_{10}(\rho) [kg/m^3]';
    cb.Ticks = log10([93 1000 7880]); cb.TickLabels = {'93 foam', '1000 water', '7880 steel'};
    plot(x_vec(ixs)*1e3, y_vec(iys)*1e3, 'r.', 'MarkerSize', 4);
    plot(focus_xy(1)*1e3, focus_xy(2)*1e3, 'k+', 'MarkerSize', 10, 'LineWidth', 1.5);
    xlabel('x [mm]'); ylabel('y [mm]');
    if sp == 1
        for n = 1:numOfEl
            text(1.08*xTr(n)*1e3, 1.08*yTr(n)*1e3, num2str(n), 'Color', 'r', ...
                 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
        end
        title(sprintf('log_{10} density, dx = %.1f mm; red = transducers, + = focus', dx*1e3));
    else
        % zoom on the foam edge next to the last transducer
        a = deg2rad(phi_arr + 180 + max(dF));
        xlim(R_in*cos(a)*1e3 + [-30 90]); ylim(R_in*sin(a)*1e3 + [-25 35]);
        title(sprintf('Zoom: foam end at %.0f deg (next to transducer 1)', phi_arr + 180 + max(dF)));
    end
end
drawnow;
print(fig, fullfile(figDir, 'foam_geometry_check.png'), '-dpng', '-r130');

if strcmp(RUN_MODE, 'geometry')
    fprintf('Geometry check done. Set RUN_MODE = ''calibrate'' or ''full'' to simulate.\n');
    return
end

%% SIMULATION
input_args = { ...
    'PlotSim', false, ...
    'RecordMovie', false, ...
    'DataCast', 'single', ...
    'PMLInside', false, ...
    'PMLSize', 20, ...
    'PMLAlpha', 2 ...
};
tic;
sensor_data = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
fprintf('Simulation time: %.1f min\n', toc/60);

T  = 1/f0;
w0 = 2*pi*f0;

%% CALIBRATION
if strcmp(RUN_MODE, 'calibrate')
    ux = double(sensor_data.ux(srcRows, :));
    uy = double(sensor_data.uy(srcRows, :));
    un = ux.*nxS + uy.*nyS;                       % inward normal velocity at source pixels

    win = t >= t(end) - 10*T;                     % last 10 cycles
    A_last  = fitAmp(un(:, win), t(win), w0);
    winE = t >= 5*T & t < 10*T;                   % cycles 6-10 (before the far-wall echo)
    A_early = fitAmp(un(:, winE), t(winE), w0);

    v_rec = mean(A_last);
    calScale = v_target / v_rec;                  % linear model -> exact scaling
    fprintf('\n================ SOURCE CALIBRATION ================\n');
    fprintf('Input amplitude (source.ux/uy): %.5f m/s\n', v_in);
    fprintf('Recorded normal velocity at source pixels, last 10 cycles: mean %.5f m/s (min %.5f, max %.5f)\n', ...
        v_rec, min(A_last), max(A_last));
    fprintf('Recorded normal velocity at source pixels, cycles 6-10:   mean %.5f m/s\n', mean(A_early));
    for n = 1:numOfEl
        fprintf('  element %d: %.5f m/s\n', n, mean(A_last(elOfPix == n)));
    end
    fprintf('Scale factor = %.5f -> new input amplitude = %.5f m/s\n', calScale, calScale*v_in);
    fprintf('====================================================\n');
    save(calFile, 'calScale', 'v_target', 'v_in', 'v_rec', 'A_last', 'A_early', 'dx', 'elOfPix');
end

%% FOCUS PRESSURE AND ENVELOPE CHECK
p_focus = double(sensor_data.p(focusRow, :));
scaleP  = 1;
if strcmp(RUN_MODE, 'calibrate')
    scaleP = calScale;   % pressures of the calibrated case (linear scaling)
    fprintf('\nPressures below are scaled by %.5f to the calibrated input.\n', scaleP);
end
p_focus = scaleP * p_focus;
env = envelopeCheck(p_focus, t, f0);

%% MAX PRESSURE AND LOCATION (as before, water region incl. foam)
Pabs = scaleP * max(abs(double(sensor_data.p_max_all)), abs(double(sensor_data.p_min_all)));
Pabs2D = nan(Nx, Ny);
Pabs2D(water_mask) = Pabs(water_mask);
[pMax, iMax] = max(Pabs2D(:), [], 'omitnan');
[ixm, iym] = ind2sub([Nx Ny], iMax);
fprintf('2D global maximum (water + foam): %.2f kPa at x = %.1f mm, y = %.1f mm (r = %.1f mm)\n', ...
    pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3, hypot(x_vec(ixm), y_vec(iym))*1e3);
Pw = Pabs2D;  Pw(foam_mask) = nan;
[pMaxW, iMaxW] = max(Pw(:), [], 'omitnan');
[ixw, iyw] = ind2sub([Nx Ny], iMaxW);
fprintf('2D global maximum (water only):   %.2f kPa at x = %.1f mm, y = %.1f mm\n', ...
    pMaxW/1e3, x_vec(ixw)*1e3, y_vec(iyw)*1e3);
fprintf('Focus: peak |p| = %.2f kPa\n', max(abs(p_focus))/1e3);

figure(25);
imagesc(x_vec*1e3, y_vec*1e3, Pabs2D'/1000);
set(gca,'YDir','normal'); axis image; hold on;
plot(x_vec(ixm)*1e3, y_vec(iym)*1e3, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
xlabel('x [mm]'); ylabel('y [mm]');
title('2D maximum absolute pressure [kPa]');
colormap(gray); colorbar;
print(gcf, fullfile(figDir, ['foam_pmax_' RUN_MODE '.png']), '-dpng', '-r130');

figure(6); clf;
plot(t*1e3, p_focus/1e3, 'LineWidth', 1); hold on; grid on;
plot(env.tc*1e3, env.a/1e3, 'r.-');
xlabel('Time [ms]'); ylabel('Pressure [kPa]');
title('Pressure at focus (red: per-cycle amplitude)');
print(gcf, fullfile(figDir, ['foam_pfocus_' RUN_MODE '.png']), '-dpng', '-r130');

save(fullfile(scriptDir, ['foam_results_' RUN_MODE '.mat']), 'p_focus', 't', 'env', ...
     'Pabs2D', 'pMax', 'ixm', 'iym', 'pMaxW', 'scaleP', 'calScale', 'v_in', '-v7.3');

%% ---------------- local functions ----------------
function A = fitAmp(s, tt, w)
% amplitude of the w-component of every row of s (least squares, with offset)
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
c = M \ s.';
A = hypot(c(1, :), c(2, :)).';
end

function env = envelopeCheck(p, t, f0)
% per-cycle amplitude at f0; change over the last 10 cycles; extra time estimate
T = 1/f0;  nC = floor(t(end)/T);
a = zeros(1, nC);  tc = zeros(1, nC);
for k = 1:nC
    idx = t >= (k-1)*T & t < k*T;
    a(k)  = fitAmp(p(idx), t(idx), 2*pi*f0);
    tc(k) = (k - 0.5)*T;
end
last10 = a(end-9:end);
change = (last10(end) - last10(1)) / last10(end);
fprintf('\nEnvelope at focus, last 10 cycles: %.2f -> %.2f kPa, change = %+.2f %%\n', ...
    last10(1)/1e3, last10(end)/1e3, 100*change);
extra = 0;
if abs(change) > 0.02
    d = diff(a(end-9:end));                       % per-cycle increments
    if all(d > 0) || all(d < 0)
        q = exp(polyfit(1:numel(d), log(abs(d)), 1));  q = q(1);   % increment ratio per cycle
        if q < 1
            % future increments d_last*q^j; find m so that the change over the
            % 10 cycles ending m cycles from now is below 2 %
            aEnd = a(end);  dl = d(end);
            for m = 1:100000
                inc = dl*q.^(1:m);
                aNow = aEnd + sum(inc);
                w10 = sum(inc(max(1, m-8):m));     % last 9 increments of the window
                if m < 9, w10 = w10 + sum(d(end-(8-m):end)); end
                if abs(w10)/abs(aNow) < 0.02, break; end
            end
            extra = m*T;
            fprintf('Envelope still changing (increment ratio %.3f per cycle).\n', q);
            fprintf('Estimated extra run time: ~%d cycles = %.3f ms (new t_end ~ %.3f ms), steady amplitude ~ %.2f kPa\n', ...
                m, extra*1e3, (t(end) + extra)*1e3, (aEnd + dl*q/(1 - q))/1e3);
        else
            fprintf('Envelope increments are not decaying (ratio %.3f): no reliable estimate; run longer and re-check.\n', q);
            extra = NaN;
        end
    else
        fprintf('Envelope is not monotonic over the last 10 cycles (beating): no reliable estimate.\n');
        extra = NaN;
    end
else
    fprintf('Envelope steady within 2 %% over the last 10 cycles.\n');
end
env = struct('a', a, 'tc', tc, 'change', change, 'extra', extra);
end
