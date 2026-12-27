% nonlin_planewave_test3D.m
% 3D version of nonlin_planewave_test.m: 40 kHz plane wave in lossless water,
% periodic in y and z, compared with the Fubini solution. Both 3D solvers:
%   elastic: pstdElastic3D_nonlin      (own; elastic solver + nonlinear water)
%   fluid:   kspaceFirstOrder3D_nlmask (k-Wave's nonlinear fluid solver)
% dx = 1 mm (grid of the 3D vessel runs), dt rule of the vessel runs, 5 MPa.
% The source plane sits in 2 mm of linear water (see the 2D test).
% PASS: harmonics 2-5 within TOL at all distances where the theory is > 0.5 % of P0.

clearvars
scriptDir = fileparts(mfilename('fullpath'));
resDir = fullfile(scriptDir, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
f0 = 40e3;  c0 = 1480;  rho0 = 1000;  BonA = 4.96;  beta = 1 + BonA/2;  w = 2*pi*f0;
P0 = 5e6;  dx = 1e-3;  X_REC = 0.05:0.05:0.40;  T_END = 0.65e-3;  NCYC = 10;  NH = 5;  TOL = 0.02;
Nx = round(0.48/dx) - 40;  Ny = 16;  Nz = 16;
kgrid = kWaveGrid(Nx, dx, Ny, dx, Nz, dx);
dt = 0.15*dx/5759;  Nt = ceil(T_END/dt) + 1;  kgrid.setTime(Nt, dt);  t = kgrid.t_array;
iSrc = round(0.010/dx);  iRec = iSrc + round(X_REC/dx);  xRec = (iRec - iSrc - 0.5)*dx;
xLin = 2e-3;  linCells = (1:Nx)' <= iSrc + round(xLin/dx);
xNl = xRec - (round(xLin/dx) + 0.5)*dx;
ramp = min(t*f0/4, 1);  ramp = 0.5*(1 - cos(pi*ramp));  unitSig = ramp.*sin(w*t);
last = t > t(end) - NCYC/f0;
args = {'PlotSim', false, 'DataCast', 'gpuArray-single', 'PMLInside', false, ...
        'PMLSize', [20 0 0], 'PMLAlpha', [2 0 0]};
sensor.mask = false(Nx, Ny, Nz);  sensor.mask(iRec, Ny/2, Nz/2) = true;  sensor.record = {'p'};
allPass = true;  rows = [];
for solverName = ["elastic", "fluid"]
    for nl = [false true]
        medium = struct();  medium.density = rho0*ones(Nx, Ny, Nz);
        B = BonA*ones(Nx, Ny, Nz);  B(linCells, :, :) = 0;
        if solverName == "elastic"
            medium.sound_speed_compression = c0*ones(Nx, Ny, Nz);
            medium.sound_speed_shear = zeros(Nx, Ny, Nz);
            medium.alpha_coeff_compression = zeros(Nx, Ny, Nz);
            medium.alpha_coeff_shear = zeros(Nx, Ny, Nz);
            if nl, B(B == 0) = NaN; medium.BonA = B; end
            s = sensor;  s.snap_mask = false(Nx, Ny, Nz);  s.snap_mask(iRec(end), Ny/2, Nz/2) = true;
        else
            medium.sound_speed = c0*ones(Nx, Ny, Nz);
            if nl, medium.BonA = B; end
            s = sensor;
        end
        source = struct('u_mask', false(Nx, Ny, Nz), 'u_mode', 'additive');
        source.u_mask(iSrc, :, :) = true;
        if nl, uAmp = P0/pPerU.(solverName); else, uAmp = 1e6/(rho0*c0); end
        if solverName == "elastic"
            source.ux = single(uAmp*ones(Ny*Nz, 1));  source.u_sig = single(unitSig);
            tic;  sd = pstdElastic3D_nonlin(kgrid, medium, source, s, args{:});
        else
            source.ux = single(uAmp*unitSig);
            tic;  sd = kspaceFirstOrder3D_nlmask(kgrid, medium, source, s, args{:});
        end
        p = double(gather(sd.p));
        fprintf('%s %s: %.1f min (%.2f ms per step)\n', solverName, string(nl), toc/60, toc/Nt*1e3);
        if any(~isfinite(p(:))), error('unstable'); end
        H = harmonics(p(:, last), t(last), f0, NH);
        if ~nl
            pPerU.(solverName) = mean(H(1, :))/uAmp;
            fprintf('  linear: amplitude spread %.3f %%, 2nd harmonic %.4f %%\n', ...
                100*(max(H(1,:)) - min(H(1,:)))/mean(H(1,:)), 100*max(H(2,:)./H(1,:)));
            continue
        end
        sg = xNl*beta*w*P0/(rho0*c0^3);
        fprintf('  %8s %3s %12s %12s %9s\n', 'x [mm]', 'n', 'solver [kPa]', 'Fubini [kPa]', 'error');
        for n = 1:NH
            F = P0*2./(n*sg).*besselj(n, n*sg);  err = H(n, :)./F - 1;  use = F > 5e-3*P0;
            if n > 1, allPass = allPass && all(abs(err(use)) <= TOL); end
            for k = find(use)
                fprintf('  %8.2f %3d %12.3f %12.3f %8.2f%%\n', xRec(k)*1e3, n, H(n, k)/1e3, F(k)/1e3, 100*err(k));
            end
            rows = [rows; repmat([double(solverName == "fluid"), n], numel(sg), 1), xRec(:)*1e3, H(n,:)'/1e3, F(:)/1e3]; %#ok<AGROW>
        end
    end
end
T = array2table(rows, 'VariableNames', {'fluid', 'harmonic', 'x_mm', 'solver_kPa', 'fubini_kPa'});
save(fullfile(resDir, 'nonlin_planewave_test3D.mat'), 'T', 'allPass');
% elastic vs fluid directly
e = T(T.fluid == 0, :);  f = T(T.fluid == 1, :);
fprintf('largest difference elastic vs fluid, harmonics 2-5: %.2f %%\n', ...
    100*max(abs(e.solver_kPa(e.harmonic > 1)./f.solver_kPa(f.harmonic > 1) - 1)));
if allPass, res = 'PASS'; else, res = 'FAIL'; end
fprintf('RESULT: %s (tolerance %.0f %%)\nTEST FINISHED OK\n', res, TOL*100);

function H = harmonics(s, tt, f0, nH)
M = ones(numel(tt), 1);
for n = 1:nH, M = [M, cos(2*pi*n*f0*tt(:)), sin(2*pi*n*f0*tt(:))]; end %#ok<AGROW>
C = M \ s.';
H = hypot(C(2:2:end, :), C(3:2:end, :));
end
