% compare_nonlin.m
% Comparison of the runs of case2_nonlin_2D.m and case2_nonlin_3D.m (3 ms, vessel
% without rubber and foam): for each dimension and solver, nonlinear vs linear water.
%   - max |p| in water and its position
%   - map difference nonlinear - linear (rms in % of the rms linear map, largest)
%   - harmonics 40/80/120 kHz, last 10 cycles, at the focus and at the axis point
%     nearest the maximum; "created by the nonlinearity" = harmonic of (nonlinear -
%     linear), because echoes make apparent harmonics even in the linear runs
%   - largest 80 / 120 kHz amplitude created by the nonlinearity on the axis lines
% Missing runs are skipped. Output: figures_logs\nl_compare_T3ms_log.txt + .png

clearvars
code = fileparts(mfilename('fullpath'));  logs = fullfile(code, 'figures_logs');
resDir = fullfile(code, 'results_mat');   % .mat results live here (since 25 Dec 2026)
if ~isfolder(resDir), mkdir(resDir); end
diary(fullfile(logs, 'nl_compare_T3ms_log.txt'));
fprintf('Comparison of linear and nonlinear water, vessel without rubber/foam, 3 ms (%s)\n\n', char(datetime('now')));
cases = {2, 'elastic'; 2, 'fluid'; 3, 'elastic'; 3, 'fluid'};
lin = {'linear', 'nonlinear'};
ends = {'', 'dx1_results.mat', 'results_onerun.mat'};
fileOf = @(d, s, nl) fullfile(resDir, sprintf('nl%dD_%s_%s_T3ms_%s', d, s, lin{nl+1}, ends{d}));
tab = {};  maps = {};
for c = 1:size(cases, 1)
    [d, s] = cases{c, :};
    fL = fileOf(d, s, false);  fN = fileOf(d, s, true);
    if ~isfile(fL) || ~isfile(fN), fprintf('%dD %s: results missing, skipped\n', d, s); continue, end
    A = load(fL);  B = load(fN);
    fprintf('==== %dD %s ====\n', d, s);
    for r = {A, B}
        R = r{1};
        if d == 2, pos = [R.x_vec(R.ixm), R.y_vec(R.iym)]; else, pos = [R.x_vec(R.ixm), R.y_vec(R.iym), R.z_vec(R.izm)]; end
        fprintf('  %-9s max|p| %8.2f kPa at %s mm | face velocity %.4f x v0 | AMP %.5f, calScale %.5f\n', ...
            lin{R.NONLIN+1}, R.pMax/1e3, mat2str(round(pos*1e4)/10), R.Afb*R.sc/R.v0, R.AMP, R.calScale);
    end
    dMax = 100*(B.pMax/A.pMax - 1);
    fprintf('  change of max|p| by the nonlinearity: %+.3f %%\n', dMax);
    % maps
    if d == 2
        PA = A.Pabs;  PB = B.Pabs;  w = A.water_mask;
    else
        PA = load(strrep(fL, 'results_onerun', 'Pabs3D_onerun'), 'Pabs', 'water_mask');  w = PA.water_mask;  PA = PA.Pabs;
        PB = load(strrep(fN, 'results_onerun', 'Pabs3D_onerun'), 'Pabs');  PB = PB.Pabs;
    end
    dm = double(PB(w)) - double(PA(w));
    rmsD = 100*rms(dm)/rms(double(PA(w)));  maxD = max(abs(dm));
    fprintf('  map nonlinear - linear in water: rms %.3f %% of the rms linear map, largest %.2f kPa\n', rmsD, maxD/1e3);
    % harmonics created by the nonlinearity
    t = A.t;  q = t > t(end) - 10/40e3;
    Hf = harm(B.pFocus(q) - A.pFocus(q), t(q));
    fprintf('  focus: linear 40 kHz %.1f kPa; created by the nonlinearity at 40/80/120 kHz: %s kPa = %s %% of 40 kHz\n', ...
        abs(A.Hf(1))/1e3, mat2str(round(abs(Hf')/10)/100), mat2str(round(1000*abs(Hf')/abs(A.Hf(1)))/10));
    if isequal(A.posNear, B.posNear)
        Hn = harm(B.pNear(q) - A.pNear(q), t(q));
        fprintf('  near the max %s mm: linear 40 kHz %.1f kPa; created at 40/80/120 kHz: %s kPa = %s %%\n', ...
            mat2str(round(A.posNear*1e4)/10), abs(A.Hn(1))/1e3, mat2str(round(abs(Hn')/10)/100), ...
            mat2str(round(1000*abs(Hn')/abs(A.Hn(1)))/10));
    else
        Hn = nan(3, 1);  fprintf('  near-max points differ between the runs, skipped\n');
    end
    dH = abs(B.Hax - A.Hax);                       % 3 x axis points
    [m2, i2] = max(dH(2, :));  [m3, i3] = max(dH(3, :));
    fprintf('  axis lines: largest 80 kHz created %.2f kPa (%.2f %% of the local 40 kHz), largest 120 kHz created %.2f kPa (%.2f %%)\n', ...
        m2/1e3, 100*m2/abs(A.Hax(1, i2)), m3/1e3, 100*m3/abs(A.Hax(1, i3)));
    tab(end+1, :) = {sprintf('%dD %s', d, s), A.pMax/1e3, B.pMax/1e3, dMax, rmsD, ...
        100*abs(Hf(2))/abs(A.Hf(1)), 100*abs(Hf(3))/abs(A.Hf(1)), 100*abs(Hn(2))/abs(A.Hn(1)), 100*abs(Hn(3))/abs(A.Hn(1))}; %#ok<SAGROW>
    if d == 2, maps(end+1, :) = {tab{end, 1}, A.x_vec, A.y_vec, PA, PB, w}; %#ok<SAGROW>
    else, maps(end+1, :) = {sprintf('%s, z = %.1f mm', tab{end, 1}, A.z_vec(A.izm)*1e3), A.x_vec, A.y_vec, ...
            PA(:, :, A.izm), PB(:, :, A.izm), w(:, :, A.izm)}; end %#ok<SAGROW>
    fprintf('\n');
end
if ~isempty(tab)
    T = cell2table(tab, 'VariableNames', {'case', 'maxp_lin_kPa', 'maxp_nl_kPa', 'change_pct', 'map_rms_diff_pct', ...
        'focus_80k_pct', 'focus_120k_pct', 'nearmax_80k_pct', 'nearmax_120k_pct'});
    disp(T);
    writetable(T, fullfile(logs, 'nl_compare_T3ms.csv'));
    fig = figure('Color', 'w', 'Position', [30 30 1500 420*size(maps, 1)], 'Visible', 'off');
    for k = 1:size(maps, 1)
        [nm, xv, yv, PA, PB, w] = maps{k, :};
        PA = double(PA)/1e3;  PB = double(PB)/1e3;  PA(~w) = nan;  PB(~w) = nan;  cm = max([PA(:); PB(:)]);
        Z = {PA, PB, PB - PA};  ttl = {'linear', 'nonlinear', 'nonlinear - linear'};
        for j = 1:3
            subplot(size(maps, 1), 3, 3*(k-1) + j);
            imagesc(xv*1e3, yv*1e3, Z{j}', 'AlphaData', ~isnan(Z{j}'));  axis image;  set(gca, 'YDir', 'normal');
            cb = colorbar;  title(cb, 'kPa');  title(sprintf('%s: max|p|, %s', nm, ttl{j}));
            if j < 3, clim([0 cm]); else, m = max(abs(Z{3}(:))); clim([-m m]);
                up = linspace(0, 1, 128)'; colormap(gca, [up up ones(128,1); ones(128,1) flipud(up) flipud(up)]); end
        end
    end
    print(fig, fullfile(logs, 'nl_compare_T3ms_maps.png'), '-dpng', '-r110');
end
diary off;

function H = harm(s, tt)
M = ones(numel(tt), 1);
for n = 1:3, M = [M, cos(2*pi*n*40e3*tt(:)), sin(2*pi*n*40e3*tt(:))]; end %#ok<AGROW>
C = M \ s(:);  H = C(2:2:end) - 1i*C(3:2:end);
end
