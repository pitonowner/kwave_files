function out = runCase_elastic(dx, t_end, CFL, L, opts)
% RUNCASE_ELASTIC  One run of the case2_elastic_311 model at grid step dx.
%   out = runCase_elastic(dx, t_end, CFL, L, opts)
%   dx    - grid step [m]
%   t_end - simulation end time [s]
%   CFL   - CFL number (default 0.3)
%   L     - physical domain size [m] (default 0.512)
%   opts  - optional struct:
%       .sensorXY       K x 2 extra sensor points [x y] in metres
%                       (the pot centre is always sensor point 1)
%       .recordU        true -> also record particle velocity ux, uy
%       .activeElements indices of transducers to fire (default: all 8)
%       .plotMasks      false -> skip the geometry figure (default: true)
%       .ampScale       multiplier on the drive signal (default 1); use the
%                       calibration factor from testsource.m so that the
%                       water next to the wall really moves at v0
% Everything that depends on the grid is built inside, so each call is
% independent of the previous one.

if nargin < 3 || isempty(CFL),  CFL  = 0.3;      end
if nargin < 4 || isempty(L),    L    = 0.512;    end
if nargin < 5 || isempty(opts), opts = struct(); end

%% GRID
dy = dx;
PMLSize = 20;
% Pick Nx >= L/dx so that Nx + 2*PMLSize has only prime factors <= 7 (fast FFT)
Nx = round(L/dx);
while max(factor(Nx + 2*PMLSize)) > 7
    Nx = Nx + 1;
end
Ny = Nx;
kgrid = kWaveGrid(Nx, dx, Ny, dy);

%% TRANSDUCERS
freq      = 40000;
numOfEl   = 8;
angleSpac = 18;
trDiam    = 0.055;
potDiam   = 0.45;
arrayRadius = potDiam/2;

if isfield(opts, 'activeElements') && ~isempty(opts.activeElements)
    activeEl = opts.activeElements(:).';
else
    activeEl = 1:numOfEl;
end

%% STEEL POT GEOMETRY
wallThi = 0.0017;
Rout = arrayRadius + wallThi;

x_vec = kgrid.x_vec(:);
y_vec = kgrid.y_vec(:);
[Xxy, Yxy] = ndgrid(x_vec, y_vec);
Rxy = hypot(Xxy, Yxy);

inner_mask = Rxy <= arrayRadius;
outer_mask = Rxy <= Rout;
steel_mask = outer_mask & ~inner_mask;

%% MEDIUM
waterCp = 1480;  waterRho = 1000;
steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;

medium = struct();
medium.sound_speed_compression = waterCp  * ones(Nx, Ny);
medium.sound_speed_shear       = zeros(Nx, Ny);
medium.density                 = waterRho * ones(Nx, Ny);
medium.sound_speed_compression(steel_mask) = steel_cp;
medium.sound_speed_shear(steel_mask)       = steel_cs;
medium.density(steel_mask)                 = steel_rho;
medium.alpha_coeff_compression = zeros(Nx, Ny);
medium.alpha_coeff_shear       = zeros(Nx, Ny);

%% TIME
kgrid.makeTime(steel_cp, CFL, t_end);
t  = kgrid.t_array;
Nt = numel(t);

%% SOURCE MASKS (arc patches on outer steel surface)
arcSize = angleSpac*(numOfEl - 1);
angles  = deg2rad(-(arcSize/2):angleSpac:(arcSize/2));
thetaGrid = atan2(Yxy, Xxy);
outerSurfaceMask = steel_mask & (Rxy >= Rout - dx);

source = struct();
source.u_mask = false(Nx, Ny);
patch_masks = cell(1, numOfEl);
for n = activeEl
    dTheta = atan2(sin(thetaGrid - angles(n)), cos(thetaGrid - angles(n)));
    u = Rout*dTheta;
    patch_masks{n} = outerSurfaceMask & (u.^2 <= (trDiam/2)^2);
    source.u_mask = source.u_mask | patch_masks{n};
end

%% SOURCE SIGNAL
wallDispAmp = 0.2879e-6;
v0 = 2*pi*freq*wallDispAmp;
ampScale = 1;
if isfield(opts, 'ampScale') && ~isempty(opts.ampScale), ampScale = opts.ampScale; end
sourceSig = single(ampScale * v0 * sin(2*pi*freq*t));   % v0 stays the TARGET velocity

source_pixels = find(source.u_mask);
nSource = numel(source_pixels);
source.ux = zeros(nSource, Nt, 'single');
source.uy = zeros(nSource, Nt, 'single');
for n = activeEl
    idx = find(patch_masks{n});
    [~, loc] = ismember(idx, source_pixels);
    [ix, iy] = ind2sub([Nx, Ny], idx);
    xL = x_vec(ix);  yL = y_vec(iy);
    rL = hypot(xL, yL);
    source.ux(loc,:) = single(-xL./rL) * sourceSig;
    source.uy(loc,:) = single(-yL./rL) * sourceSig;
end

%% SENSORS: pot centre first, then any extra points
sensorXY = [0 0];
if isfield(opts, 'sensorXY') && ~isempty(opts.sensorXY)
    sensorXY = [sensorXY; opts.sensorXY];
end
[~, ixs] = min(abs(x_vec - sensorXY(:,1).'), [], 1);   % nearest grid nodes
[~, iys] = min(abs(y_vec - sensorXY(:,2).'), [], 1);
linIdx = sub2ind([Nx, Ny], ixs, iys);

sensor = struct();
sensor.mask = false(Nx, Ny);
sensor.mask(linIdx) = true;
recordU = isfield(opts, 'recordU') && opts.recordU;
if recordU
    sensor.record = {'p', 'u'};
else
    sensor.record = {'p'};
end
% k-Wave returns sensor rows in MATLAB linear-index order of the mask
[~, row] = ismember(linIdx, find(sensor.mask));

%% PLOT GEOMETRY (water / steel / transducers / sensors) for this case
if ~isfield(opts, 'plotMasks') || opts.plotMasks
    maskPlot = zeros(Nx, Ny);              % 0 = water outside the pot
    maskPlot(inner_mask)    = 1;           % 1 = water inside the pot
    maskPlot(steel_mask)    = 2;           % 2 = steel wall
    maskPlot(source.u_mask) = 3;           % 3 = transducer (priority over steel)
    maskPlot(sensor.mask)   = 4;           % 4 = sensor points

    cmap = [0.85 0.92 1.00;   % outside water
            0.55 0.75 1.00;   % inside water
            0.35 0.35 0.35;   % steel
            1.00 0.20 0.10;   % transducer
            0.00 0.70 0.20];  % sensor
    if numel(activeEl) == numOfEl
        elStr = 'all elements';
    else
        elStr = ['elements ' mat2str(activeEl)];
    end
    xmm = x_vec*1e3;  ymm = y_vec*1e3;

    figure('Color', 'w', 'Name', sprintf('Geometry dx=%.2f mm, %s', dx*1e3, elStr));

    % Full domain
    subplot(1,2,1);
    imagesc(ymm, xmm, maskPlot, [-0.5 4.5]);   % rows = x, columns = y (k-Wave)
    axis image; colormap(gca, cmap);
    cb = colorbar; cb.Ticks = 0:4;
    cb.TickLabels = {'water out', 'water in', 'steel', 'transducer', 'sensor'};
    xlabel('y [mm]'); ylabel('x [mm]');
    title(sprintf('dx = %.2f mm, Nx = %d, %s', dx*1e3, Nx, elStr));
    % sensor markers (single cells are invisible on a large grid)
    hold on;
    plot(sensorXY(:,2)*1e3, sensorXY(:,1)*1e3, 'o', 'Color', cmap(5,:), ...
         'MarkerSize', 5, 'LineWidth', 1.5);

    % Zoom on the active transducers
    subplot(1,2,2);
    imagesc(ymm, xmm, maskPlot, [-0.5 4.5]);
    axis image; colormap(gca, cmap);
    [sx, sy] = ind2sub([Nx, Ny], source_pixels);
    pad = 10;   % mm
    xlim([min(ymm(sy)) - pad, max(ymm(sy)) + pad]);
    ylim([min(xmm(sx)) - pad, max(xmm(sx)) + pad]);
    xlabel('y [mm]'); ylabel('x [mm]');
    title(sprintf('Zoom: %d source points, wall = %.1f cells', nSource, wallThi/dx));
    hold on;
    plot(sensorXY(:,2)*1e3, sensorXY(:,1)*1e3, 'o', 'Color', cmap(5,:), ...
         'MarkerSize', 6, 'LineWidth', 1.5);
    drawnow;
end

%% RUN
input_args = {'PlotSim', false, 'DataCast', 'single', ...
              'PMLInside', false, 'PMLSize', PMLSize, 'PMLAlpha', 2};
sd = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
if isstruct(sd), p = sd.p; else, p = sd; end
p = double(p);

%% OUTPUT
out.dx         = dx;
out.Nx         = Nx;
out.dt         = kgrid.dt;
out.t          = t;
out.p          = p(row(1), :);          % pot centre
out.peak       = max(abs(out.p));
out.wallCells  = wallThi/dx;
out.nSourcePts = nSource;
out.v0         = v0;
out.ampScale   = ampScale;
out.rhoCv0     = waterRho*waterCp*v0;   % plane-wave reference pressure
out.angles     = angles;
out.activeEl   = activeEl;

for k = 1:size(sensorXY, 1)
    out.pts(k).xy_req  = sensorXY(k, :);                 % requested point
    out.pts(k).xy_grid = [x_vec(ixs(k)), y_vec(iys(k))]; % actual grid node
    out.pts(k).p       = p(row(k), :);
    if recordU
        out.pts(k).ux = double(sd.ux(row(k), :));
        out.pts(k).uy = double(sd.uy(row(k), :));
    end
end
end
