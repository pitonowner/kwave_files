% nonlin_planewave_test.m
% Check of pstdElastic2D_nonlin (option B) against an analytic solution:
% a 40 kHz plane wave in lossless water, periodic in y, travelling in +x.
%
% Analytic solution of the lossless Westervelt equation before shock (Fubini):
%     p_n(x) = P0 * 2/(n*s) * J_n(n*s),   s = x/x_s,   x_s = rho*c^3/(beta*w*P0)
% P0 = amplitude at the source, beta = 1 + B/(2A). For small s the second harmonic is
%     p_2(x) = beta*w*x*P0^2 / (2*rho*c^3)
% which is also what a COMSOL frequency-domain model with the monopole source
%     Qm = -2*beta*w^2*p1^2/(rho^2*c^4)   (w = 2*pi*f0, peak amplitudes)
% must give, so the csv file of this script can be compared with COMSOL directly.
%
% For each grid: one linear run (gives P0 per unit input), then nonlinear runs at
% the pressures in P_LIST. The time step rule is the one of the vessel model.
%
% PASS: 2nd harmonic within TOL at all distances, harmonics 3-5 within TOL at the
% largest distance (only where the theory is above 0.1 % of P0).
%
% Output: nonlin_planewave_test.mat / .csv, figures_logs\nonlin_planewave_test.png

clearvars
scriptDir = fileparts(mfilename('fullpath'));
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
figDir = fullfile(scriptDir, 'figures_logs');

f0 = 40e3;  c0 = 1480;  rho0 = 1000;  BonA = 4.96;
beta = 1 + BonA/2;  w = 2*pi*f0;
P_LIST  = [1e6, 5e6];            % source pressure amplitudes [Pa]
DX_LIST = [1e-3, 0.5e-3];        % grid steps of the 3D and the 2D vessel model
X_REC   = (0.05:0.05:0.40);      % wanted distances from the source [m]
T_END   = 0.65e-3;               % front reaches 0.40 m at 0.27 ms, ramp ends 0.1 ms later
NCYC    = 10;                    % whole cycles at the end used for the harmonics
NH      = 5;
TOL     = 0.02;

try, g = gpuDevice; castType = 'gpuArray-single'; fprintf('GPU: %s\n', g.Name);
catch, castType = 'single'; end

rows = [];  allPass = true;
for iG = 1:numel(DX_LIST)
    dx = DX_LIST(iG);
    Nx = round(0.48/dx) - 40;  Ny = 32;         % 480 / 960 points with the PML
    kgrid = kWaveGrid(Nx, dx, Ny, dx);
    dt = 0.15*dx/5759;                          % same rule as in the vessel model
    Nt = ceil(T_END/dt) + 1;
    kgrid.setTime(Nt, dt);
    t = kgrid.t_array;

    % same solver branch as in the vessel model (absorption fields present, value 0)
    medium = struct();
    medium.sound_speed_compression = c0*ones(Nx, Ny);
    medium.sound_speed_shear       = zeros(Nx, Ny);
    medium.density                 = rho0*ones(Nx, Ny);
    medium.alpha_coeff_compression = zeros(Nx, Ny);
    medium.alpha_coeff_shear       = zeros(Nx, Ny);

    iSrc = round(0.010/dx);                     % ux lives at x + dx/2
    iRec = iSrc + round(X_REC/dx);
    xRec = (iRec - iSrc - 0.5)*dx;              % true distance from the source plane
    sensor = struct();
    sensor.mask = false(Nx, Ny);  sensor.mask(iRec, Ny/2) = true;
    sensor.record = {'p'};

    ramp = min(t*f0/4, 1);  ramp = 0.5*(1 - cos(pi*ramp));      % 4-cycle smooth start
    unitSig = ramp.*sin(w*t);
    % no PML in y: the grid is periodic in y and the source plane covers the whole
    % period. (With a y-PML the source misses the PML cells; at dx = 1 mm that
    % launched a travelling y-mode that beat with the plane wave.)
    args = {'PlotSim', false, 'DataCast', castType, 'PMLInside', false, ...
            'PMLSize', [20 0], 'PMLAlpha', [2 0]};
    % the source plane sits in a 2 mm linear water layer: an additive source inside
    % nonlinear water creates its own 2nd harmonic at the source (not in the vessel
    % model, where the source is in the linear steel)
    xLin = 2e-3;  linCells = (1:Nx)' <= iSrc + round(xLin/dx);
    last = t > t(end) - NCYC/f0;

    for iP = 0:numel(P_LIST)                    % 0 = linear calibration run
        source = struct();
        source.u_mask = false(Nx, Ny);  source.u_mask(iSrc, :) = true;
        source.u_mode = 'additive';
        medium.BonA = nan(Nx, Ny);
        if iP == 0
            uAmp = 1e6/(rho0*c0);
        else
            uAmp = P_LIST(iP)/pPerU;
            medium.BonA(:) = BonA;
            medium.BonA(linCells, :) = NaN;
        end
        source.ux = single(uAmp*unitSig);
        tic;
        sd = pstdElastic2D_nonlin(kgrid, medium, source, sensor, args{:});
        p = double(gather(sd.p));
        fprintf('dx %.1f mm, run %d of %d: %.1f min\n', dx*1e3, iP, numel(P_LIST), toc/60);
        if any(~isfinite(p(:))), error('Simulation unstable: NaN/Inf.'); end
        H = harmonics(p(:, last), t(last), f0, NH);             % NH x distance

        if iP == 0
            pPerU = mean(H(1, :))/uAmp;
            fprintf('  linear: amplitude spread over distance %.3f %%, 2nd harmonic %.4f %% (should be 0)\n', ...
                100*(max(H(1, :)) - min(H(1, :)))/mean(H(1, :)), 100*max(H(2, :)./H(1, :)));
            continue
        end

        P0 = P_LIST(iP);
        xNl = xRec - (round(xLin/dx) + 0.5)*dx;      % distance travelled in nonlinear water
        s  = xNl*beta*w*P0/(rho0*c0^3);
        fprintf('  P0 = %.1f MPa, distance/shock distance up to %.3f\n', P0/1e6, s(end));
        fprintf('  %8s %3s %12s %12s %9s\n', 'x [mm]', 'n', 'solver [kPa]', 'Fubini [kPa]', 'error');
        for n = 1:NH
            F = P0*2./(n*s).*besselj(n, n*s);
            err = H(n, :)./F - 1;
            use = F > 1e-3*P0;
            if n == 2, chk = use; else, chk = use & (1:numel(s)) == numel(s); end
            allPass = allPass && all(abs(err(chk)) <= TOL);
            for k = find(use)
                fprintf('  %8.2f %3d %12.3f %12.3f %8.2f%%\n', xRec(k)*1e3, n, H(n, k)/1e3, F(k)/1e3, 100*err(k));
            end
            rows = [rows; repmat([dx*1e3, P0/1e6, n], numel(s), 1), xRec(:)*1e3, H(n, :)'/1e3, F(:)/1e3, 100*err(:)]; %#ok<AGROW>
        end
    end
end

T = array2table(rows, 'VariableNames', {'dx_mm', 'P0_MPa', 'harmonic', 'x_mm', 'solver_kPa', 'fubini_kPa', 'error_percent'});
writetable(T, fullfile(scriptDir, 'nonlin_planewave_test.csv'));
save(fullfile(resDir, 'nonlin_planewave_test.mat'), 'T', 'f0', 'c0', 'rho0', 'BonA', 'TOL', 'allPass');

fig = figure('Color', 'w', 'Position', [50 50 1300 520], 'Visible', 'off');
for iP = 1:numel(P_LIST)
    subplot(1, numel(P_LIST), iP);  hold on;  grid on;
    col = lines(NH - 1);  hL = [];  txt = {};
    for n = 2:NH
        q = T.P0_MPa == P_LIST(iP)/1e6 & T.harmonic == n;
        a = T(q & T.dx_mm == 0.5, :);  b = T(q & T.dx_mm == 1, :);
        if max(a.fubini_kPa) < P_LIST(iP)/1e3*1e-3, continue, end
        hL(end + 1) = plot(a.x_mm, a.fubini_kPa, '-', 'Color', col(n-1, :), 'LineWidth', 1.4); %#ok<SAGROW>
        plot(b.x_mm, b.solver_kPa, 's', 'Color', col(n-1, :));
        plot(a.x_mm, a.solver_kPa, 'o', 'Color', col(n-1, :), 'MarkerFaceColor', col(n-1, :), 'MarkerSize', 5);
        txt{end + 1} = sprintf('%d kHz', 40*n); %#ok<SAGROW>
    end
    xlabel('Distance from the source [mm]');  ylabel('Amplitude [kPa]');
    legend(hL, txt, 'Location', 'northwest');
    title({sprintf('Plane wave in water, %.0f MPa at 40 kHz', P_LIST(iP)/1e6), ...
           'line: analytic, dots: solver 0.5 mm, squares: solver 1 mm'});
end
print(fig, fullfile(figDir, 'nonlin_planewave_test.png'), '-dpng', '-r150');

if allPass, res = 'PASS'; else, res = 'FAIL'; end
fprintf('RESULT: %s (tolerance %.0f %%)\nTEST FINISHED OK\n', res, TOL*100);

function H = harmonics(s, tt, f0, nH)
% amplitudes at f0 ... nH*f0 of every row of s (least squares, with offset)
M = ones(numel(tt), 1);
for n = 1:nH, M = [M, cos(2*pi*n*f0*tt(:)), sin(2*pi*n*f0*tt(:))]; end %#ok<AGROW>
C = M \ s.';
H = hypot(C(2:2:end, :), C(3:2:end, :));
end
