%% 1D nonlinear propagation, N = 2: second harmonic with and without losses
% Second-harmonic solution of the harmonic-balance system in the
% quasilinear approximation with thermoviscous losses:
%
%   P2(x) = beta*w*P1^2/(4*a1*rho*c^3) * [exp(-2*a1*x) - exp(-4*a1*x)]
%
%   maximum at  x = ln(2)/(2*a1),  value  beta*w*P1^2/(16*a1*rho*c^3)
%   lossless limit (2*a1*x << 1):  P2(x) -> beta*w*P1^2/(2*rho*c^3) * x
%
% P1, P2 are PHYSICAL PEAK amplitudes; phasor moduli are half of these.
% The figures show the analytical curves only; k-Wave is still run and
% compared in the console as a numerical check.
%
% NOTE ON ABSORPTION: at 40 kHz in water a1 = 4.2e-5 Np/m and the maximum
% falls at 8.3 km, far outside the validity range of the two-harmonic model
% (xbar = 15 m), so the two curves coincide. Set alpha_exagg > 1 to move the
% maximum inside the domain and make the difference visible.
%
% Requires the k-Wave toolbox on the MATLAB path (www.k-wave.org).

clear; close all; clc;

%% ---------------- Physical parameters ---------------------------------
c0     = 1480;        % sound speed, water [m/s]
rho0   = 1000;        % density, water [kg/m^3]
BonA   = 5;           % B/A of water; beta = 1 + B/(2A) = 3.5
beta   = 1 + BonA/2;  % coefficient of nonlinearity
delta  = 4.3e-6;      % sound diffusivity [m^2/s]
f0     = 40e3;        % drive frequency [Hz]
w0     = 2*pi*f0;
P1     = 2.5e5;       % physical peak pressure at the source [Pa]

lambda = c0/f0;
xbar   = rho0*c0^3/(beta*w0*P1);          % shock formation distance [m]

%% ---------------- Absorption ------------------------------------------
alpha1_true = w0^2*delta/(2*c0^3);        % [Np/m], from the derivation
alpha_exagg = 1;                       % 1 = real water 5500
alpha1      = alpha1_true*alpha_exagg;

x_peak_th  = log(2)/(2*alpha1);                          % position of maximum
P2_peak_th = beta*w0*P1^2/(16*alpha1*rho0*c0^3);         % value at maximum

fprintf('lambda = %.1f mm, xbar = %.1f m\n', lambda*1e3, xbar);
fprintf('alpha1 true = %.3e Np/m, used = %.3e Np/m (x%g)\n', ...
        alpha1_true, alpha1, alpha_exagg);
fprintf('Predicted 2nd-harmonic maximum: %.1f Pa at x = %.2f m\n', ...
        P2_peak_th, x_peak_th);

%% ---------------- Grid ------------------------------------------------
ppw_at_2f = 12;                           % points per wavelength at 2*f0
dx  = (lambda/2)/ppw_at_2f;
L   = 4.0;                                % domain length [m]
Nx  = round(L/dx);
kgrid = kWaveGrid(Nx, dx);
fprintf('Nx = %d, dx = %.2f mm, sigma at x = L: %.3f\n', Nx, dx*1e3, L/xbar);

%% ---------------- Medium ----------------------------------------------
medium.sound_speed = c0;
medium.density     = rho0;
medium.BonA        = BonA;
% alpha1 [Np/m at f0] -> k-Wave units [dB/(MHz^y cm)] with y = 2:
medium.alpha_coeff = 8.686*alpha1/100/(f0/1e6)^2;
medium.alpha_power = 2;                   % must be 2 to match the derivation

%% ---------------- Time base -------------------------------------------
t_transit = L/c0;
M         = 2000;                           % periods in the analysis window 20
t_end     = 1.3*t_transit + M/f0;
kgrid.makeTime(medium.sound_speed, 0.3, t_end);
dt = kgrid.dt;

%% ---------------- Source ----------------------------------------------
src_pos                = 10;
source.p_mask          = zeros(Nx,1);
source.p_mask(src_pos) = 1;
source.p               = P1*sin(w0*kgrid.t_array);

%% ---------------- Sensor ----------------------------------------------
sensor.mask   = ones(Nx,1);
sensor.record = {'p'};
sensor.record_start_index = floor((t_end - M/f0)/dt) + 1;

%% ---------------- Run k-Wave (console check only) ---------------------
input_args = {'PMLInside', false, 'PlotSim', false};
sensor_data = kspaceFirstOrder1D(kgrid, medium, source, sensor, input_args{:});
p_rec = sensor_data.p;
t_rec = (0:size(p_rec,2)-1)*dt;

T_win = t_rec(end) - t_rec(1);
A2 = zeros(Nx,1);
for ix = 1:Nx
    s = double(p_rec(ix,:));
    A2(ix) = abs( 2/T_win * trapz(t_rec, s.*exp(-1i*2*w0*t_rec)) );
end
x = (0:Nx-1).'*dx - (src_pos-1)*dx;

%% ---------------- Analytical curves -----------------------------------
xa = linspace(0, L, 2000).';
P2_absorb   = beta*w0*P1^2/(4*alpha1*rho0*c0^3) ...
              .* (exp(-2*alpha1*xa) - exp(-4*alpha1*xa));
P2_lossless = beta*w0*P1^2/(2*rho0*c0^3).*xa;

%% ---------------- Figure 1: linear scale ------------------------------
figure('Name','2nd harmonic: lossless vs absorption','Position',[100 100 720 480]);
plot(xa, P2_lossless/1e3, 'k--', 'LineWidth', 1.4); hold on;
plot(xa, P2_absorb/1e3,   'r-',  'LineWidth', 1.6);
xlabel('distance from source x [m]');
ylabel('2nd harmonic peak amplitude [kPa]');
title(sprintf('2nd harmonic, f_0 = %g kHz, P_1 = %g kPa, \\alpha_1 = %.3g Np/m', ...
      f0/1e3, P1/1e3, alpha1));
legend('lossless', 'with absorption', 'Location','northwest');
grid on;

%% ---------------- Figure 2: dB scale ----------------------------------
% Normalized to the source amplitude: 20*log10(P2/P1)
lvl_lossless = 20*log10(P2_lossless/P1);
lvl_absorb   = 20*log10(P2_absorb/P1);

figure('Name','2nd harmonic in dB','Position',[840 100 720 480]);
plot(xa, lvl_lossless, 'k--', 'LineWidth', 1.4); hold on;
plot(xa, lvl_absorb,   'r-',  'LineWidth', 1.6);
xlabel('distance from source x [m]');
ylabel('normalized level [dB re P_1]');
title(sprintf('2nd harmonic level, f_0 = %g kHz, \\alpha_1 = %.3g Np/m', ...
      f0/1e3, alpha1));
legend('lossless', 'with absorption', 'Location','southeast');
ylim([-60 0]); grid on;

%% ---------------- Console check against k-Wave ------------------------
valid = x > 0;
xv = x(valid);
if x_peak_th < max(xv)
    [peak_kw, ipk] = max(A2(valid));
    fprintf('\n2nd harmonic peak: k-Wave %.1f Pa at x = %.2f m\n', ...
            peak_kw, xv(ipk));
    fprintf('                   theory %.1f Pa at x = %.2f m (%.2f%% diff)\n', ...
            P2_peak_th, x_peak_th, 100*abs(peak_kw-P2_peak_th)/P2_peak_th);
else
    fprintf('\nMaximum at x = %.0f m lies outside the domain.\n', x_peak_th);
    pf = polyfit(xv, A2(valid), 1);
    slope_theory = beta*w0*P1^2/(2*rho0*c0^3);
    fprintf('P2 growth slope: k-Wave %.1f Pa/m, theory %.1f Pa/m (%.2f%% diff)\n', ...
            pf(1), slope_theory, 100*abs(pf(1)-slope_theory)/slope_theory);
end