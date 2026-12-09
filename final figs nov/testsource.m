% TESTSOURCE  Check how much pressure/velocity the wall source really injects.
% Compares the field just inside the wall, in front of one transducer,
% with the plane-wave reference p = rho*c*v0 (~107 kPa).
%   Case A: only one element fires  -> pure source output, no focusing
%   Case B: all 8 elements fire     -> same points with neighbours active
% Uses runCase_elastic.m
clear; close all;

dx    = 1e-3;
t_end = 0.12e-3;   % ~5 cycles; reflection from the far wall needs ~0.3 ms
CFL   = 0.3;

arrayRadius = 0.225;
el    = 5;                                  % element at +9 deg
theta = deg2rad(-63 + 18*(el-1));           % element angle (same as model)
d     = [1 2 3 5 10 20 50]*1e-3;            % distance inward from wall [m]
r     = arrayRadius - d(:);
xy    = [r*cos(theta), r*sin(theta)];

opts = struct('sensorXY', xy, 'recordU', true);

optsA = opts;  optsA.activeElements = el;
A = runCase_elastic(dx, t_end, CFL, [], optsA);
B = runCase_elastic(dx, t_end, CFL, [], opts);

v0 = A.v0;  pRef = A.rhoCv0;
nx = -cos(theta);  ny = -sin(theta);        % inward normal at the element

fprintf('\nv0 = %.4f m/s, reference rho*c*v0 = %.1f kPa\n', v0, pRef/1e3);
for C = {A, B}
    R = C{1};
    if numel(R.activeEl) == 1
        fprintf('\n--- Case A: only element %d fires ---\n', el);
    else
        fprintf('\n--- Case B: all elements fire ---\n');
    end
    fprintf('%8s | %10s | %8s | %10s | %8s | %12s\n', ...
        'd [mm]', 'p [kPa]', 'p/pRef', 'un [m/s]', 'un/v0', 'p/(rho c un)');
    for k = 2:numel(R.pts)                  % k = 1 is the pot centre
        P  = R.pts(k);
        un = P.ux*nx + P.uy*ny;             % inward normal velocity
        pA = max(abs(P.p));  uA = max(abs(un));
        fprintf('%8.1f | %10.1f | %8.2f | %10.4f | %8.2f | %12.2f\n', ...
            d(k-1)*1e3, pA/1e3, pA/pRef, uA, uA/v0, pA/(1000*1480*uA));
    end
    fprintf('centre peak (t <= %.2f ms): %.1f kPa\n', t_end*1e3, R.peak/1e3);
end

%% Calibration factor (model is linear -> scale the drive amplitude)
% Use the near-wall normal velocity of the single-element case (d = 1..3 mm)
unNear = zeros(1, 3);
for k = 2:4
    P = A.pts(k);
    unNear(k-1) = max(abs(P.ux*nx + P.uy*ny));
end
ampScale = v0 / mean(unNear);
fprintf('\nCalibration factor ampScale = %.4f  (source over-drives by %.1fx)\n', ...
        ampScale, 1/ampScale);
fprintf('Expected corrected centre peak = old peak * %.4f\n', ampScale);
fprintf('Use: runCase_elastic(dx, t_end, CFL, [], struct(''ampScale'', %.4f))\n', ampScale);
fprintf('NOTE: recompute it if you change dx, CFL or the wall/source geometry.\n');

%% Plots
t_ms = A.t*1e3;
figure('Color', 'w');
subplot(2,1,1); hold on; grid on;
for k = 2:numel(A.pts), plot(t_ms, A.pts(k).p/1e3); end
yline( pRef/1e3, 'k--');  yline(-pRef/1e3, 'k--');
title(sprintf('Case A (element %d only): pressure near the wall', el));
xlabel('Time [ms]'); ylabel('p [kPa]');
legend([arrayfun(@(x) sprintf('d = %g mm', x*1e3), d, 'Uni', 0), {'\pm\rhocv_0'}], ...
       'Location', 'eastoutside');

subplot(2,1,2); hold on; grid on;
for k = 2:numel(A.pts)
    plot(t_ms, A.pts(k).ux*nx + A.pts(k).uy*ny);
end
yline( v0, 'k--');  yline(-v0, 'k--');
title('Case A: inward normal particle velocity near the wall');
xlabel('Time [ms]'); ylabel('u_n [m/s]');
