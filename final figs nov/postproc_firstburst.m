% postproc_firstburst.m
% Re-scale a saved onerun result with the FIRST-BURST face velocity instead of
% the last-10-cycles one. First burst = from 2 cycles after the start until the
% first echo comes back to the transducer wall (~0.55 ms).
% Uses the <tag>focus_onerun.mat written by the v2_fullmap / v3_air scripts
% (contains p_focus scaled by calScale, Aun_cyc, tc_u, v0, t).
% Set FOCUS_FILE (and optionally FB_WIN = [t1 t2] in s) before calling.

if ~exist('FOCUS_FILE', 'var'), FOCUS_FILE = 'rubfoam_v3air_rho12_focus_onerun.mat'; end
if ~exist('FB_WIN', 'var'),     FB_WIN = [2/40e3, 0.55e-3]; end
S = load(FOCUS_FILE, 'p_focus', 't', 'calScale', 'Aun_cyc', 'tc_u', 'v0');
fprintf('File: %s\n', FOCUS_FILE);

sel = S.tc_u >= FB_WIN(1) & S.tc_u <= FB_WIN(2);
Afb = mean(S.Aun_cyc(:, sel), 'all');                 % mean face velocity, first burst
cv  = std(mean(S.Aun_cyc(:, sel), 1)) / Afb;          % variation over the cycles
calFB = S.v0 / Afb;
ratio = calFB / S.calScale;
fprintf('First burst %.3f-%.3f ms (%d cycles): face velocity %.3f m/s (cycle-to-cycle variation %.1f %%)\n', ...
    FB_WIN*1e3, nnz(sel), Afb, 100*cv);
fprintf('  per-pixel range in first burst: %.3f ... %.3f m/s\n', ...
    min(mean(S.Aun_cyc(:, sel), 2)), max(mean(S.Aun_cyc(:, sel), 2)));
fprintf('calScale: last 10 cycles %.5f -> first burst %.5f (pressures x %.3f)\n', S.calScale, calFB, ratio);

p = S.p_focus * ratio;                                % focus pressure, first-burst scaling
[pk, ik] = max(abs(p));
fb = S.t >= FB_WIN(1) & S.t <= FB_WIN(2);
fprintf('Focus peak |p| (whole run): %.1f kPa at t = %.3f ms\n', pk/1e3, S.t(ik)*1e3);
fprintf('Focus peak |p| within the first burst: %.1f kPa\n', max(abs(p(fb)))/1e3);
fprintf('Multiply every other pressure of this run (log, maps) by %.3f\n', ratio);
