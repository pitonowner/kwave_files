function source_test_2D(SRC, DX, T_END)
% 2D test of the transducer source (geometry of case2_elastic_311_rubfoam_v3_air.m):
%   SRC = 'outer' - additive velocity source in the outer 1 mm of the wall (as before)
%   SRC = 'full'  - additive velocity source in the whole 1.7 mm wall thickness
% For this source: 1) calibration run over the first burst, 2) run to T_END with ONE
% scaling factor for all transducers, 3) run to T_END with one factor PER transducer.
% Target: first-burst (0.05-0.55 ms) normal velocity amplitude v0 = 0.1101 m/s,
% averaged over all source cells. Results: source_test_2D_<SRC>_dx<DX>.mat
%   e.g.  source_test_2D('full', 1e-3, 3e-3)
if nargin < 2 || isempty(DX), DX = 1e-3; end
if nargin < 3 || isempty(T_END), T_END = 3e-3; end
resDir = fullfile(fileparts(mfilename('fullpath')), 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
outFile = fullfile(resDir, sprintf('source_test_2D_%s_dx%g.mat', SRC, DX*1e3));
fprintf('===== SOURCE %s, dx = %g mm =====\n', SRC, DX*1e3);
cal = simulate(SRC, DX, ones(8, 1), 0.551e-3);
report('calibration (input 1 x v0)', cal);
shared = simulate(SRC, DX, ones(8, 1)*cal.v0/cal.Amean, T_END);
report('ONE factor for all', shared);
save(outFile, 'cal', 'shared', '-v7.3');
perEl  = simulate(SRC, DX, cal.v0./cal.Ael, T_END);
report('one factor PER transducer', perEl);
save(outFile, 'cal', 'shared', 'perEl', '-v7.3');
fprintf('SOURCE TEST %s FINISHED OK\n', SRC);
end

function report(name, R)
fprintf('\n--- %s ---\n', name);
fprintf('AMP: %s\n', mat2str(R.AMP', 4));
fprintf('source cells per transducer: %s\n', mat2str(R.nCells));
fprintf('first-burst velocity / v0, source cells:        %s  mean %.3f, max/min %.2f\n', mat2str(R.Ael'/R.v0, 3), R.Amean/R.v0, max(R.Ael)/min(R.Ael));
fprintf('first-burst velocity / v0, full wall thickness: %s  max/min %.2f\n', mat2str(R.Awall'/R.v0, 3), max(R.Awall)/min(R.Awall));
fprintf('first-burst velocity / v0, water 5 mm inside:   %s  max/min %.2f\n', mat2str(R.Awat'/R.v0, 3), max(R.Awat)/min(R.Awat));
fprintf('max|p| in water %.2f kPa at (%.1f, %.1f) mm; max|p| at the focus %.2f kPa; t_end %.3f ms\n', ...
    R.pMax/1e3, R.pos*1e3, max(abs(R.p_focus))/1e3, R.t(end)*1e3);
end

function R = simulate(SRC, DX, AMP, t_end)
AIR_RHO = 12;  NOLAYERS = false;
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


%% TIME
CFL = 0.15 * min(1, dx/0.5e-3);
kgrid.makeTime(steel_cp, CFL, t_end);
t = kgrid.t_array;  Nt = numel(t);
%% ARC-SHAPED TRANSDUCER SOURCE MASKS (unchanged)
thetaGrid = atan2(Yxy, Xxy);
srcThi = 1e-3;                                         % physical source-layer thickness [m]
if strcmp(SRC, 'full'), outerSurfaceMask = steel_mask;        % whole wall thickness
else, outerSurfaceMask = steel_mask & (Rxy >= Rout - srcThi); end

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

%% SOURCE SIGNAL: additive, inward normal, one input factor per transducer
v0 = 2*pi*f0*4.3814e-7;                  % 0.1101 m/s
source.u_mode = 'additive';
sp = find(source.u_mask);  [ixs, iys] = ind2sub([Nx Ny], sp);
elOf = zeros(Nx, Ny);
for n = 1:numOfEl, elOf(patch_masks{n}) = n; end
elSrc = elOf(sp);  rS = hypot(x_vec(ixs), y_vec(iys));
sig = single(v0 * sin(2*pi*f0*t));
source.ux = single(-AMP(elSrc).*x_vec(ixs)./rS) * sig;
source.uy = single(-AMP(elSrc).*y_vec(iys)./rS) * sig;

%% SENSORS: focus, all wall cells and water cells 5 mm inside the wall at every transducer
elArc = zeros(Nx, Ny);
for n = 1:numOfEl
    dTheta = atan2(sin(thetaGrid - angles(n)), cos(thetaGrid - angles(n)));
    elArc((Rout*dTheta).^2 <= (trDiam/2)^2) = n;
end
wall_mask = steel_mask & elArc > 0;
wat_mask  = waterOnly_mask & elArc > 0 & Rxy > arrayRadius - 6e-3 & Rxy <= arrayRadius - 5e-3;
sensor.mask = focus_mask | wall_mask | wat_mask;
sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
idx = find(sensor.mask);
useGPU = false;  try, gpuDevice; useGPU = true; catch, end
if useGPU, castType = 'gpuArray-single'; else, castType = 'single'; end
d = pstdElastic2D(kgrid, medium, source, sensor, 'PlotSim', false, 'RecordMovie', false, ...
    'DataCast', castType, 'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2);
d = structfun(@gather, d, 'UniformOutput', false);
if any(~isfinite(d.p(:))) || any(~isfinite(d.p_max_all(:))), error('Simulation unstable.'); end

%% VELOCITY: amplitude of the inward normal velocity per cell and cycle
nxA = -Xxy(idx)./max(Rxy(idx), eps);  nyA = -Yxy(idx)./max(Rxy(idx), eps);
un = double(d.ux).*nxA + double(d.uy).*nyA;
T0 = 1/f0;  nC = floor(t(end)/T0 + 1e-6);  tc = ((1:nC) - 0.5)*T0;
A = zeros(numel(idx), nC);  Af = zeros(1, nC);
p_focus = double(d.p(idx == find(focus_mask), :));
for k = 1:nC
    ii = t >= (k-1)*T0 & t < k*T0;
    M = [cos(2*pi*f0*t(ii)'), sin(2*pi*f0*t(ii)'), ones(nnz(ii), 1)];
    c = M \ un(:, ii).';       A(:, k) = hypot(c(1, :), c(2, :)).';
    c = M \ p_focus(ii).';     Af(k) = hypot(c(1), c(2));
end
fb = tc >= 2*T0 & tc <= 0.55e-3;
Afb = mean(A(:, fb), 2);  e = elArc(idx);
pick = @(m) accumarray(e(m(idx)), Afb(m(idx)), [numOfEl 1], @mean);
R.Ael = pick(source.u_mask);  R.Awall = pick(wall_mask);  R.Awat = pick(wat_mask);
R.Amean = mean(Afb(source.u_mask(idx)));
R.Acyc = zeros(numOfEl, nC);
sr = source.u_mask(idx);
for n = 1:numOfEl, R.Acyc(n, :) = mean(A(sr & e == n, :), 1); end
R.nCells = accumarray(elSrc, 1, [numOfEl 1])';
P = max(abs(d.p_max_all), abs(d.p_min_all));  P(~waterOnly_mask) = nan;
[R.pMax, i] = max(P(:));  [a, b] = ind2sub([Nx Ny], i);  R.pMax = double(R.pMax);
R.pos = [x_vec(a), y_vec(b)];  R.P = P;
R.x_vec = x_vec;  R.y_vec = y_vec;  R.AMP = AMP;  R.v0 = v0;  R.t = t;  R.tc = tc;
R.p_focus = p_focus;  R.Afocus = Af;  R.SRC = SRC;  R.dx = dx;
end