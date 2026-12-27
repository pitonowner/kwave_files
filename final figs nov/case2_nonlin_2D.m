% case2_nonlin_2D.m
% 2D vessel WITHOUT rubber and foam (water, 1.7 mm steel wall, air), same set-up as
% case2_nonlin_3D.m: 1 mm grid, source = whole wall thickness under the 8
% transducers (one factor), dt rule CFL 0.15 at 5759 m/s.
%   SOLVER = 'elastic'  pstdElastic2D_nonlin      (own: elastic steel + nonlinear water)
%   SOLVER = 'fluid'    kspaceFirstOrder2D_nlmask (k-Wave fluid solver; steel as a fluid)
%   NONLIN = false / true   water B/A = 4.96
% Linear run: AMP default 0.02734, results scaled with calScale. Nonlinear run: input
% AMP*calScale of the linear run of the same solver and T_END, no scaling.
% Inputs: SOLVER, NONLIN, T_END [s] (default 2e-3), DX [m] (default 1e-3)
% Output: nl2D_<solver>_<linear|nonlinear>_T<ms>ms_dx<mm>_results.mat

clearvars -except SOLVER NONLIN T_END DX
if ~exist('SOLVER', 'var'), SOLVER = 'elastic'; end
if ~exist('NONLIN', 'var'), NONLIN = false; end
if ~exist('T_END', 'var'),  T_END = 2e-3; end
if ~exist('DX', 'var'),     DX = 1e-3; end
isFluid = strcmp(SOLVER, 'fluid');  linStr = {'linear', 'nonlinear'};
tagOf = @(nl) sprintf('nl2D_%s_%s_T%gms_dx%g_', SOLVER, linStr{nl + 1}, T_END*1e3, DX*1e3);
tag = tagOf(NONLIN);  scriptDir = fileparts(mfilename('fullpath'));
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
fprintf('2D: SOLVER = %s, %s, T_END = %.3f ms, dx = %.2f mm\n', SOLVER, linStr{NONLIN + 1}, T_END*1e3, DX*1e3);

%% GRID + GEOMETRY
dx = DX;  Nx = round(0.47/dx);  while max(factor(Nx + 40)) > 7, Nx = Nx + 1; end
Ny = Nx;  kgrid = kWaveGrid(Nx, dx, Ny, dx);
x_vec = kgrid.x_vec(:);  y_vec = kgrid.y_vec(:);  [X, Y] = ndgrid(x_vec, y_vec);  R = hypot(X, Y);
f0 = 40e3;  numOfEl = 8;  angleSpac = 18;  trDiam = 0.055;
R_in = 0.225;  Rout = R_in + 0.0017;
water_mask = R <= R_in;  steel_mask = R <= Rout & ~water_mask;  air_mask = R > Rout;

%% MEDIUM
cp = 1480*ones(Nx, Ny);  rho = 1000*ones(Nx, Ny);
cp(steel_mask) = 5759;  rho(steel_mask) = 7880;  cp(air_mask) = 343;  rho(air_mask) = 12;
medium.density = rho;
if isFluid
    medium.sound_speed = cp;
    medium.BonA = zeros(Nx, Ny);  if NONLIN, medium.BonA(water_mask) = 4.96; end
else
    medium.sound_speed_compression = cp;
    cs = zeros(Nx, Ny);  cs(steel_mask) = 3134;  medium.sound_speed_shear = cs;
    medium.BonA = nan(Nx, Ny);  if NONLIN, medium.BonA(water_mask) = 4.96; end
end

%% TIME + SOURCE
kgrid.makeTime(5759, 0.15, T_END);  t = kgrid.t_array;  Nt = numel(t);
angles = deg2rad(angleSpac*((1:numOfEl) - (numOfEl + 1)/2));
source.u_mask = false(Nx, Ny);  elOf = zeros(Nx, Ny);
for n = 1:numOfEl
    dTheta = angle(exp(1i*(atan2(Y, X) - angles(n))));
    pm = steel_mask & abs(Rout*dTheta) <= trDiam/2;
    source.u_mask = source.u_mask | pm;  elOf(pm) = n;
end
src = find(source.u_mask);  nxS = -X(src)./R(src);  nyS = -Y(src)./R(src);  elSrc = elOf(src);
v0 = 2*pi*f0*4.3814e-7;
if NONLIN
    L = load(fullfile(resDir, [tagOf(false) 'results.mat']), 'AMP', 'calScale');  AMP = L.AMP*L.calScale;
else
    AMP = 0.02734;
end
sig = single(AMP*v0*sin(2*pi*f0*t));
source.u_mode = 'additive';  source.ux = single(nxS)*sig;  source.uy = single(nyS)*sig;

%% SENSORS: focus, all source cells, water 5 mm inside the wall, axis line y = 0
[~, i0] = min(abs(x_vec));  [~, j0] = min(abs(y_vec));
wat = find(water_mask & R > R_in - 6e-3 & R <= R_in - 5e-3 & abs(atan2(Y, X)) < deg2rad(80));
[~, elW] = min(abs(atan2(Y(wat), X(wat)) - angles), [], 2);
dThW = abs(atan2(Y(wat), X(wat)) - angles(elW)');  wat = wat(R_in*dThW <= trDiam/2);  elW = elW(R_in*dThW <= trDiam/2);
nxW = -X(wat)./R(wat);  nyW = -Y(wat)./R(wat);
axIdx = sub2ind([Nx Ny], find(abs(x_vec) <= 0.2), j0*ones(nnz(abs(x_vec) <= 0.2), 1));
sensor.mask = false(Nx, Ny);  sensor.mask([sub2ind([Nx Ny], i0, j0); src; wat; axIdx]) = true;
sensor.record = {'p', 'u', 'p_max_all', 'p_min_all'};
sIdx = find(sensor.mask);
[~, fRow] = ismember(sub2ind([Nx Ny], i0, j0), sIdx);  [~, sRow] = ismember(src, sIdx);
[~, wRow] = ismember(wat, sIdx);  [~, aRow] = ismember(axIdx, sIdx);

%% SIMULATION
args = {'PlotSim', false, 'DataCast', 'gpuArray-single', 'PMLInside', false, 'PMLSize', 20, 'PMLAlpha', 2};
tic;
if isFluid, sd = kspaceFirstOrder2D_nlmask(kgrid, medium, source, sensor, args{:});
else,       sd = pstdElastic2D_nonlin(kgrid, medium, source, sensor, args{:}); end
tSim = toc;
sd = structfun(@gather, sd, 'UniformOutput', false);
if any(~isfinite(sd.p(:))) || any(~isfinite(sd.p_max_all(:))), error('Simulation unstable: NaN/Inf.'); end

%% RESULTS
T0 = 1/f0;  nC = floor(t(end)/T0 + 1e-6);  tc = ((1:nC) - 0.5)*T0;
selFB = tc >= 2/f0 & tc <= 0.55e-3;
un = double(sd.ux(sRow, :)).*nxS + double(sd.uy(sRow, :)).*nyS;
Aun = cycAmp(un, t, f0, nC);  Afb = mean(Aun(:, selFB), 'all');  calScale = v0/Afb;
if NONLIN, sc = 1; else, sc = calScale; end
Ael = accumarray(elSrc, mean(Aun(:, selFB), 2), [numOfEl 1], @mean)*sc;
unW = double(sd.ux(wRow, :)).*nxW + double(sd.uy(wRow, :)).*nyW;
Awat = accumarray(elW, mean(cycAmp(unW, t, f0, nC), 2)*sc, [numOfEl 1], @mean);
fprintf('First-burst face velocity %.4f x target (calScale %.5f); water velocity / v0 %s, mirrored mismatch %.1f %%\n', ...
    Afb/v0, calScale, mat2str(Awat'/v0, 3), 100*max(abs(Awat(1:4)./Awat(8:-1:5) - 1)));
PmaxAll = sc*double(sd.p_max_all);  PminAll = sc*double(sd.p_min_all);
Pabs = max(abs(PmaxAll), abs(PminAll));  Pw = Pabs;  Pw(~water_mask) = 0;
[pMax, iM] = max(Pw(:));  [ixm, iym] = ind2sub([Nx Ny], iM);
pFocus = sc*double(sd.p(fRow, :));  pAx = sc*double(sd.p(aRow, :));
[~, iNear] = min(abs(x_vec(mod(axIdx - 1, Nx) + 1) - x_vec(ixm)) + abs(y_vec(iym) - y_vec(j0)));
pNear = pAx(iNear, :);  posNear = [x_vec(mod(axIdx(iNear) - 1, Nx) + 1), y_vec(j0)];
last = t > t(end) - 10/f0;
Hf = harmonics(pFocus(last), t(last), f0, 3);  Hn = harmonics(pNear(last), t(last), f0, 3);
Hax = harmonics(pAx(:, last), t(last), f0, 3);
envF = cycAmp(pFocus, t, f0, nC);
fprintf('Max |p| in water %.2f kPa at (%.1f, %.1f) mm; harmonics 40/80/120 kHz [kPa] focus %s, near max (%.1f, %.1f) mm %s\n', ...
    pMax/1e3, x_vec(ixm)*1e3, y_vec(iym)*1e3, mat2str(abs(Hf')/1e3, 4), posNear*1e3, mat2str(abs(Hn')/1e3, 4));
fprintf('Simulation %.1f min\n', tSim/60);
save(fullfile(resDir, [tag 'results.mat']), 'SOLVER', 'NONLIN', 'T_END', 'dx', 'AMP', 'calScale', 'sc', 'Afb', 'v0', ...
    'Ael', 'Awat', 'pMax', 'ixm', 'iym', 'x_vec', 'y_vec', 'Pabs', 'PmaxAll', 'PminAll', 'water_mask', ...
    'pFocus', 'pNear', 'posNear', 't', 'Hf', 'Hn', 'Hax', 'axIdx', 'envF', 'tc', 'tSim', '-v7.3');
fprintf('RUN FINISHED OK\n');

function A = cycAmp(s, t, f0, nC)
A = zeros(size(s, 1), nC);  T0 = 1/f0;
for k = 1:nC
    q = t >= (k-1)*T0 & t < k*T0;  M = [cos(2*pi*f0*t(q)'), sin(2*pi*f0*t(q)'), ones(nnz(q), 1)];
    c = M \ s(:, q).';  A(:, k) = hypot(c(1, :), c(2, :)).';
end
end

function H = harmonics(s, tt, f0, nH)
M = ones(numel(tt), 1);
for n = 1:nH, M = [M, cos(2*pi*n*f0*tt(:)), sin(2*pi*n*f0*tt(:))]; end %#ok<AGROW>
C = M \ s.';  H = C(2:2:end, :) - 1i*C(3:2:end, :);
end
