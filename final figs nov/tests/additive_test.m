% additive_test.m
% Why does the ADDITIVE velocity source overshoot so much in the vessel model
% (face velocity 20-60x the input) when it gives only ~1.3x on a straight
% steel/water interface with a 1-cell source layer (dirichlet_test.m, case 1)?
% Two suspects, tested separately on the same small grid:
%   B  2-cell source layer (as in the vessel, srcThi = 1 mm) on a straight interface
%   C  1-cell source layer on a 45-deg (staircase) interface, normal (1,1)/sqrt(2)
%      -> ux and uy both driven, as on the curved wall
%   D  45 deg + 2 cells (both effects)
%   A  reference: straight, 1 cell (= dirichlet_test case 1)
% Steel half-space against water, 40 kHz sine, v0 = 0.110 m/s, 200 us, CFL 0.15.
% Output: table (log), figures_logs/additive_test.png, additive_test_results.mat

clearvars; close all
kwavePath = 'C:\Users\dmitriibe\Documents\matFilesModeling\k-wave-main\k-Wave';
if isempty(which('pstdElastic2D')), addpath(kwavePath); end
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures_logs');
if ~exist(figDir, 'dir'), mkdir(figDir); end

Nx = 216;  Ny = 216;  dx = 0.5e-3;  PMLSize = 20;
kgrid = kWaveGrid(Nx, dx, Ny, dx);
[I, J] = ndgrid(1:Nx, 1:Ny);
steel_cp = 5759; steel_cs = 3134; steel_rho = 7880;
f0 = 40e3;  v0 = 0.11012;  t_end = 200e-6;  CFL = 0.15;
kgrid.makeTime(steel_cp, CFL, t_end);
t = kgrid.t_array;  Nt = numel(t);
sig = v0 * sin(2*pi*f0*t);
win = t >= t_end - 3/f0;   early = t >= 1/f0 & t < 2/f0;
input_args = {'PlotSim', false, 'DataCast', 'single', 'PMLInside', false, ...
              'PMLSize', PMLSize, 'PMLAlpha', 2};

ic = 108;  jc = 108;                       % patch centre
C = struct('name', {'A straight, 1 cell', 'B straight, 2 cells', 'C 45 deg, 1 cell', 'D 45 deg, 2 cells'}, ...
           'geom', {'straight', 'straight', 'diag', 'diag'}, 'thick', {1, 2, 1, 2});
R = struct([]);

for c = 1:numel(C)
    switch C(c).geom
        case 'straight'                    % steel x-index <= ic, normal +x
            steel = I <= ic;
            lvl = ic - I;                  % 0 = last steel row
            along = J - jc;  inPatch = abs(along) <= 20;            % 41 cells = 20.5 mm
            n = [1 0];
            P = [ic-1 jc; ic jc; ic+1 jc; ic+2 jc];                % behind / source / front 1 / front 2
        case 'diag'                        % steel i + j <= ic + jc, normal (1,1)/sqrt(2)
            steel = I + J <= ic + jc;
            lvl = (ic + jc) - (I + J);     % 0 = staircase surface layer
            along = I - J;  inPatch = abs(along) <= 28;             % ~20 mm along the diagonal
            n = [1 1]/sqrt(2);
            P = [ic-1 jc; ic jc; ic+1 jc; ic+1 jc+1];              % behind / source / front 0.7dx / front 1.4dx
    end
    medium = struct();
    medium.sound_speed_compression = 1480 * ones(Nx, Ny);
    medium.sound_speed_shear       = zeros(Nx, Ny);
    medium.density                 = 1000 * ones(Nx, Ny);
    medium.sound_speed_compression(steel) = steel_cp;
    medium.sound_speed_shear(steel)       = steel_cs;
    medium.density(steel)                 = steel_rho;

    source = struct();
    source.u_mask = steel & lvl >= 0 & lvl < C(c).thick & inPatch;
    source.ux = n(1) * sig;
    if n(2) ~= 0, source.uy = n(2) * sig; end
    source.u_mode = 'additive';

    ptIdx = sub2ind([Nx Ny], P(:,1), P(:,2));
    sensor = struct('mask', false(Nx, Ny));  sensor.mask(ptIdx) = true;
    sensor.record = {'u', 'u_non_staggered'};
    [~, row] = ismember(ptIdx, find(sensor.mask));

    fprintf('\n=== %s: %d source pixels, normal [%.3f %.3f] ===\n', C(c).name, nnz(source.u_mask), n);
    sd = pstdElastic2D(kgrid, medium, source, sensor, input_args{:});
    ux = double(sd.ux(row,:));  uy = double(sd.uy(row,:));
    uxn = double(sd.ux_non_staggered(row,:));  uyn = double(sd.uy_non_staggered(row,:));
    tvec = [n(2) -n(1)];
    vn  = n(1)*ux  + n(2)*uy;   vt  = tvec(1)*ux  + tvec(2)*uy;      % staggered
    vnn = n(1)*uxn + n(2)*uyn;  vtn = tvec(1)*uxn + tvec(2)*uyn;     % non-staggered
    R(c).name = C(c).name;  R(c).vn = vn;  R(c).vt = vt;  R(c).vnn = vnn;  R(c).vtn = vtn;
    R(c).stable = all(isfinite([vn(:); vt(:)])) && max(abs(vn(:))) < 1e3*v0;
    fprintf('  stable: %d\n', R(c).stable);
    labels = {'steel, behind source', 'source (centre)', 'water, front (1st)', 'water, front (2nd)'};
    fprintf('  %-22s %8s %8s %9s %9s %8s %8s\n', 'point', 'vn/v0', 'vt/v0', 'vn_ns/v0', 'vt_ns/v0', 'wf err', 'growth');
    for k = 1:4
        a = [fitAmp(vn(k,win), t(win)), fitAmp(vt(k,win), t(win)), fitAmp(vnn(k,win), t(win)), fitAmp(vtn(k,win), t(win))] / v0;
        wf = rms(vnn(k,win) - sig(win)) / rms(sig(win));
        gr = max(abs(vnn(k,win))) / max(max(abs(vnn(k,early))), eps);
        fprintf('  %-22s %8.3f %8.3f %9.3f %9.3f %8.3f %8.2f\n', labels{k}, a, wf, gr);
        R(c).table(k,:) = [a wf gr];
    end
end

fig = figure('Color', 'w', 'Position', [50 50 1400 900]);
tt = t*1e6;
for c = 1:numel(C)
    subplot(numel(C), 2, 2*c-1);
    plot(tt, sig, 'k--', tt, R(c).vnn(2,:), 'r', tt, R(c).vnn(3,:), 'm'); grid on;
    ylabel('m/s'); title([R(c).name ': v_n (non-stag.) source (red), water front (magenta), input (black)'], 'FontSize', 8);
    subplot(numel(C), 2, 2*c);
    plot(tt, R(c).vtn(2,:), 'b', tt, R(c).vtn(3,:), 'c'); grid on;
    title('v_t (non-stag.) at source (blue) and water front (cyan)', 'FontSize', 8);
end
xlabel('t [\mus]');
print(fig, fullfile(figDir, 'additive_test.png'), '-dpng', '-r110');
save(fullfile(scriptDir, 'additive_test_results.mat'), 'R', 'C', 'v0', 'f0', 't', 'sig');
fprintf('\nSaved figures_logs/additive_test.png and additive_test_results.mat\n');

function A = fitAmp(s, tt)
w = 2*pi*40e3;
M = [cos(w*tt(:)), sin(w*tt(:)), ones(numel(tt), 1)];
cc = M \ s(:);
A = hypot(cc(1), cc(2));
end
