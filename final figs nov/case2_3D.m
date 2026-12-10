clear; %clc;

%% Grid parameters
Nx = 384; %576;
Ny = 384; %576;
Nz = 256; %352;
dx = 1.5e-3; %1e-3;
dy = dx;
dz = dx;
kgrid = kWaveGrid(Nx,dx,Ny,dy,Nz,dz);
cx = floor(Nx/2) + 1;   
cy = floor(Ny/2) + 1;  
cz = floor(Nz/2) + 1;   

%% Transducers parameters
freq = 40000;     % 40 kHz frequency
numOfEl = 8;      % number of transducers
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diameter of transducer
potDiam = 0.45;
potHeight = 0.28;  
trHeight = 0.11;  % z-coordinate of transducers center
trRad = trDiam/2;   % transducer radius
arrayRadius = potDiam / 2;
gridTrRad = round(trRad/dx);
radGrid = round(arrayRadius / dx);

%% MEDIUM
% Water
cAccWater = 1480;
watDencity = 1000;

% every grid point can have different material
%medium.sound_speed = cAccWater;% * ones(Nx,Ny,Nz);
medium.density = watDencity;% * ones(Nx,Ny,Nz);

% attenuations
%medium.alpha_coeff = 0.002 * ones(Nx,Ny,Nz);
%medium.alpha_power = 2;

% Water
medium.sound_speed_compression = cAccWater * ones(Nx, Ny, Nz);
medium.sound_speed_shear = zeros(Nx, Ny, Nz);
medium.density = watDencity * ones(Nx, Ny, Nz);

% Steel: approximate initial values
% steel_cp  = 5912;  % longitudinal speed [m/s]
% steel_cs  = 3200;  % shear speed [m/s], approximate
% steel_rho = 7834;  % density [kg/m^3]

% Raplacing with data from table for 304 []
cpSteel = 5759;   % longitudinal speed [m/s]
csSteel = 3134;   % shear speed [m/s], approximate
rhoSteel = 7880;  % density [kg/m^3]

%% PHYSICAL POT GEOMETRY
wallThi = 0.0035;   % steel wall thickness [m]
wallThicDx = round(wallThi/dx);

%% delete after
Rout = arrayRadius + wallThi;

% Center the pot vertically at z = 0
zBottom = -potHeight/2;
zTop = potHeight/2;

%% TRANSDUCER HEIGHT
% trHeight is measured upward from the pot bottom [m]
zSource_m = zBottom + trHeight;
% Convert physical z-coordinate into a grid index
zSource_idx = round(cz + zSource_m/dz);
% z_pos is used as a GRID INDEX in the source-mask code
z_pos = zSource_idx * ones(1, numOfEl);
 
% Steel properties (stainless steel 304)
% steel_alpha = 0.5;   % dB/(MHz^2 cm)

% % Rubber absorber outside the wall
% rubber_alpha = 10;   % dB/(MHz^2 cm)
% rubber_cp  = 1600;
% rubber_rho = 900;
% absorber_width = 30;    % grid points??
% outer_abs = makeBall(Nx, Ny, Nz, cx, cy, cz, radGrid + wallThicDx + absorber_width);
% absorber_mask = outer_abs - outer_mask;
% absorber_mask(absorber_mask < 0) = 0;
% 
% % rubber absorber attenuations
% medium.sound_speed(absorber_mask==1) = rubber_cp;
% medium.density(absorber_mask==1)     = rubber_rho;
% medium.alpha_coeff(absorber_mask==1) = rubber_alpha;

%% STEEL POT MASK
x_m = kgrid.x_vec(:);
y_m = kgrid.y_vec(:);
z_m = kgrid.z_vec(:);
[Xxy, Yxy] = ndgrid(x_m, y_m);
Rxy = hypot(Xxy, Yxy);

% Cylindrical sidewall
sideRadialMask = (Rxy >= arrayRadius) & (Rxy <= Rout);

% Sidewall begins at the top of the bottom plate
sideZMask = reshape( (z_m >= zBottom + wallThi) & (z_m <= zTop), 1, 1, Nz);
steel_side_mask = sideRadialMask & sideZMask;

% Flat bottom plate, extending to the outside radius
bottomRadialMask = Rxy <= Rout;
bottomZMask = reshape( (z_m >= zBottom) & (z_m < zBottom + wallThi), 1, 1, Nz);
steel_bottom_mask = bottomRadialMask & bottomZMask;

% Complete steel pot: sidewall + bottom
steel_mask = steel_side_mask | steel_bottom_mask;

%% MATERIAL REGIONS

% Interior water: inside the pot wall and above the bottom plate
insideRadius = Rxy < arrayRadius;
insideHeight = reshape( (z_m >= zBottom + wallThi) & (z_m <= zTop), 1, 1, Nz);

water_mask = insideRadius & insideHeight & ~steel_mask;

medium.sound_speed_compression = single(cAccWater * ones(Nx, Ny, Nz));
medium.sound_speed_shear = zeros(Nx, Ny, Nz, 'single');
medium.density = single(watDencity * ones(Nx, Ny, Nz));

medium.sound_speed_compression(steel_mask) = cpSteel;
medium.sound_speed_shear(steel_mask) = csSteel;
medium.density(steel_mask) = rhoSteel;

%% AIR DOMAIN OUTSIDE THE STEEL POT
% Everything that is neither steel nor interior water
%air_mask = ~steel_mask & ~water_mask;
% % Air properties near room temperature
% cAir   = 343;    % compressional wave speed [m/s]
% rhoAir = 1.2;    % density [kg/m^3]
% 
% % Assign air properties
% medium.sound_speed_compression(air_mask) = cAir;
% medium.sound_speed_shear(air_mask)       = 0;
% medium.density(air_mask)                 = rhoAir;

%% ARC GEOMETRY
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

%% TIME ARRAY
%kgrid.makeTime(medium.sound_speed);
t_end = 5e-4;   % simulation time 5e-4; 
%kgrid.makeTime(medium.sound_speed_compression, [], t_end);
kgrid.makeTime(max(medium.sound_speed_compression(:)), [], t_end);

% x_pos = round(cx + radGrid*cos(angles));
% y_pos = round(cy + radGrid*sin(angles));
%r_source = radGrid  + wallThicDx+1; %+  gridTrRad
r_source = round(Rout/dx);
x_pos = round(cx + r_source*cos(angles));
y_pos = round(cy + r_source*sin(angles));
%z_pos = trHeight * ones(1,numOfEl);

%% SOURCE MASK: CURVED PATCHES ON OUTER STEEL WALL
% Use logical storage instead of a double array
source.u_mask = false(Nx, Ny, Nz);

% Store linear indices of each individual transducer patch
disc_indices = cell(1, numOfEl);
%%%%%%%%%%%%
% CONSTRUCT CURVED SOURCE PATCHES ON OUTER STEEL WALL
%Angular coordinate of every XY grid point
thetaGrid = atan2(Yxy, Xxy);

%Outermost grid points belonging to the steel sidewall
outerSurfaceMask = sideRadialMask & (Rxy >= Rout - dx);

for n = 1:numOfEl
    %Use the intended physical transducer angle
    theta_n = angles(n);

    %Angular distance from this transducer
    dTheta = atan2( sin(thetaGrid - theta_n), cos(thetaGrid - theta_n));

    %Tangential distance along the cylindrical wall [m]
    u = Rout*dTheta;
    idx = [];

    %Vertical extent of the circular aperture
    izMin = max(1, ceil(z_pos(n)-trRad/dz));
    izMax = min(Nz, floor(z_pos(n)+trRad/dz));

    for iz = izMin:izMax
        %Vertical displacement from the source centre [m]
        v = (iz-z_pos(n))*dz;
        %Circular patch on the outer cylindrical surface
        inPatch = outerSurfaceMask & (u.^2 + v^2 <= trRad^2);
        [ix, iy] = find(inPatch);
        izVec = repmat(iz, numel(ix), 1);
        idxSlice = sub2ind( [Nx, Ny, Nz], ix, iy, izVec);
        idx = [idx; idxSlice]; %#ok<AGROW>
    end

    %Save indices for later velocity assignment
    disc_indices{n} = idx;
    %Add this transducer to the combined source mask
    source.u_mask(idx) = true;
end


%%%%%%%%%%%
%% PRESCRIBED NORMAL-VELOCITY EXCITATION
% Time array
Nt = length(kgrid.t_array);
t = reshape(kgrid.t_array, 1, []);

% TEST amplitude only.
% Replace with the actual wall-motion amplitude when known.
wallDispAmp = 0.2773e-6; %0.51e-6; % displacement amplitude [m]
v0 = 2*pi*freq*wallDispAmp;        % peak velocity amplitude [m/s]

% Smooth amplitude ramp over 3 cycles
tRamp = 3/freq;
ramp = ones(size(t));
iRamp = t < tRamp;
ramp(iRamp) = 0.5*(1 - cos(pi*t(iRamp)/tRamp));

% All elements in phase.
% Equal-radius positions need no geometric focusing delays.
vSignal = v0*sin(2*pi*freq*t).*ramp;
vSignal = single(vSignal);

% Source rows must follow the ordering of find(source.u_mask)
source_pixels = find(source.u_mask);
nSource = numel(source_pixels);

% Single precision saves memory
source.ux = zeros(nSource, Nt, 'single');
source.uy = zeros(nSource, Nt, 'single');
source.uz = zeros(nSource, Nt, 'single');

% Source points have local radial inward velocity.
% The z-component is zero, so source.uz is omitted.

for n = 1:numOfEl
    idx = disc_indices{n};

    % Map this element's indices to rows in the combined source arrays
    [~, loc] = ismember(idx, source_pixels);

    % Grid indices of points on this transducer patch
    [ix, iy, ~] = ind2sub([Nx, Ny, Nz], idx);
    
    % Physical coordinates relative to the pot centre [m]
    xRel = x_m(ix);
    yRel = y_m(iy);
    
    % Local inward radial unit normal
    rLocal = hypot(xRel, yRel);
    nxLocal = -xRel ./ rLocal;
    nyLocal = -yRel ./ rLocal;

    % Apply the same velocity waveform in the local normal direction
    source.ux(loc, :) = bsxfun(@times, single(nxLocal), vSignal);
    source.uy(loc, :) = bsxfun(@times, single(nyLocal), vSignal);
end

% % Enforce the prescribed particle velocity at the source points
% assert(all(isfinite(source.ux(:))), 'source.ux contains NaN/Inf.');
% assert(all(isfinite(source.uy(:))), 'source.uy contains NaN/Inf.');

%% SENSOR: ALL WATER VOXELS
sensor.mask = water_mask;
sensor.record = {'p_max', 'p_min'};

%% RUN SIMULATION
% input_args = {
%    'PlotSim',false, 'RecordMovie',false, 'DataCast','single', 'DataRecast',false, ...
%    'PMLSize', 20
% };

%sensor_data = kspaceFirstOrder3D( kgrid, medium, source, sensor, input_args{:});
sensor_data = pstdElastic3D( kgrid, medium, source, sensor, 'DataCast', 'single', 'PlotSim', false);

%% GLOBAL MAXIMUM ABSOLUTE PRESSURE IN THE 3D WATER VOLUME
% Temporal extrema at every water voxel
PmaxVec = sensor_data.p_max(:);
PminVec = sensor_data.p_min(:);

% Maximum absolute pressure at each voxel
PabsVec = max(abs(PmaxVec), abs(PminVec));

% Map sensor-data ordering back to the full 3D grid
waterLinearIdx = find(water_mask);

% Find the global maximum over all water voxels and all recorded times
[peakPressure_Pa, localIdx] = max(PabsVec);

% Recover the corresponding 3D grid coordinates
globalIdx = waterLinearIdx(localIdx);
[ixPeak, iyPeak, izPeak] = ind2sub([Nx, Ny, Nz], globalIdx);

% Convert grid indices to physical coordinates
xPeak_mm = kgrid.x_vec(ixPeak) * 1e3;
yPeak_mm = kgrid.y_vec(iyPeak) * 1e3;
zPeak_mm = kgrid.z_vec(izPeak) * 1e3;

fprintf('\n--- GLOBAL 3D PRESSURE MAXIMUM IN WATER ---\n');
fprintf('Maximum absolute pressure: %.3f kPa\n', double(peakPressure_Pa) / 1e3);
fprintf('Coordinates: x = %.2f mm, y = %.2f mm, z = %.2f mm\n', xPeak_mm, yPeak_mm, zPeak_mm);

%% XY SLICE AT Z OF GLOBAL MAXIMUM PRESSURE
%% PLOT XY PRESSURE FIELD AT THE GLOBAL MAXIMUM'S Z-COORDINATE

% Reconstruct the 3D absolute peak-pressure field from sensor data
Pabs3D = nan(Nx, Ny, Nz, 'single');
Pabs3D(waterLinearIdx) = single(PabsVec);

% Extract the XY plane at the global maximum's z-coordinate
Pxy = squeeze(Pabs3D(:, :, izPeak))';

% Hide points outside the water
waterXY = water_mask(:, :, izPeak)';
Pxy(~waterXY) = NaN;

% Convert coordinates to mm and pressure to kPa
x_mm = kgrid.x_vec * 1e3;
y_mm = kgrid.y_vec * 1e3;
Pxy_kPa = Pxy / 1e3;

% Plot
figure(12);
imagesc(x_mm, y_mm, Pxy_kPa);
set(gca, 'YDir', 'normal');
axis image;
hold on;
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('Absolute pressure in XY plane at maximum Z'));
cb = colorbar;
ylabel(cb, 'Maximum absolute pressure [kPa]');
clim([100 2400]);
hold off;
%%%%%%%%%%%%%%%
% Angular coordinate of every XY grid point
% thetaGrid = atan2(Yxy, Xxy);
% 
% % Select the outermost voxels belonging to the steel sidewall
% outerSurfaceMask = sideRadialMask & ...
%     (Rxy >= Rout - 0.75*dx);
% 
% % Grid index corresponding to the radius of the pot
% r_source = round(Rout/dx);
% 
% % Transducer centre positions, for reference and plotting
% x_pos = round(cx + r_source*cos(angles));
% y_pos = round(cy + r_source*sin(angles));
% z_pos = cz*ones(1, numOfEl);
% 
% % Physical source height is at the middle of the pot
% z_source_m = (z_pos - cz)*dz;
% 
% for n = 1:numOfEl
% 
%     % Angular displacement from transducer centre
%     dTheta = atan2( ...
%         sin(thetaGrid - angles(n)), ...
%         cos(thetaGrid - angles(n)));
% 
%     % Tangential coordinate along the curved wall [m]
%     u = Rout*dTheta;
% 
%     idx = [];
% 
%     % Restrict the patch to the circular aperture's vertical extent
%     izMin = max(1, ceil(z_pos(n) - a/dz));
%     izMax = min(Nz, floor(z_pos(n) + a/dz));
% 
%     for iz = izMin:izMax
% 
%         % Vertical coordinate relative to transducer centre [m]
%         v = z_m(iz) - z_source_m(n);
% 
%         % Circular patch on the OUTER cylindrical surface
%         inPatch = outerSurfaceMask & ...
%                   (u.^2 + v^2 <= a^2);
% 
%         [ix, iy] = find(inPatch);
% 
%         izVec = repmat(iz, numel(ix), 1);
% 
%         idxSlice = sub2ind( ...
%             [Nx, Ny, Nz], ix, iy, izVec);
% 
%         idx = [idx; idxSlice]; %#ok<AGROW>
%     end
% 
%     disc_indices{n} = idx;
%     source.u_mask(idx) = true;
% end
% 
% %% CHECKS
% 
% fprintf('Number of transducers: %d\n', numOfEl);
% fprintf('Transducer angles [deg]: ');
% fprintf('%.1f ', angles_deg);
% fprintf('\n');
% 
% fprintf('Active source voxels: %d\n', nnz(source.u_mask));
% 
% % These source points should lie in the steel sidewall
% sourceOutsideWall = nnz(source.u_mask & ~steel_side_mask);
% 
% fprintf('Source voxels outside steel sidewall: %d\n', ...
%     sourceOutsideWall);
% 
% assert(nnz(source.u_mask) > 0, ...
%     'ERROR: source mask is empty.');
% 
% assert(sourceOutsideWall == 0, ...
%     'ERROR: source points extend outside the steel sidewall.');
% 
% % For this intended model, source/steel overlap is expected
% fprintf('Source voxels overlapping steel: %d\n', ...
%     nnz(source.u_mask & steel_mask));
% 
% 
% % for n = 1:numOfEl
% %     source.u_mask = source.u_mask + disc_masks{n};
% % end
% % source.u_mask(source.u_mask>0)=1;
% 
% % figure(1);
% % water_mask = inner_mask;
% % imagesc( 1*water_mask + 4*source.u_mask ); %+ 2*steel_mask + 3*absorber_mask + 4*source.u_mask
% % axis image;
% % colorbar;
% % title('1=water,  4=transducer'); %2=steel, 3=absorber,
% % colormap(gray);
% 
% %effSq = pi * ( trDiam / 2 )^2 * numOfEl;   % total emitting area  
% %soundInt = genPower / effSq;               % W/m^2
% %pressAmpl = sqrt( 2 * watDencity * cAccWater * soundInt );
% 
% % ACTIVE TRANSDUCER AREA
% S = pi * (trDiam/2)^2;
% 
% % ACOUSTIC INTENSITY I = P/S
% I = powerEff / S;
% 
% % SURFACE VELOCITY AMPLITUDE
% % Plane-wave relation:
% % I = (1/2) * rho * c * v0^2
% % therefore: v0 = sqrt(2*I/(rho*c))
% v0 = sqrt(2 * I / (watDencity * cAccWater));
% % v0 = 0.00355; %% ???????
% disp('Surface velocity amplitude v0 [m/s]:');
% disp(v0);
% 
% %% Focusing delays
% focus_x = cx;
% focus_y = cy;
% 
% % Distance from transducer n to the focus point
% for n = 1:numOfEl
%     R( n ) = sqrt( ( ( x_pos( n ) - focus_x ) * dx )^2 + ( ( y_pos( n ) - focus_y ) * dy )^2 );
% end
% 
% % Propagation time calculation
% tau = R / medium.sound_speed(cx,cy);
% tau = max(tau) - tau;
% samplDelay = round(tau / kgrid.dt);
% 
% %% SOURCE SIGNAL
% % ASSIGN SOURCE SIGNAL
% Nt = length(kgrid.t_array);   % Number of time samples
% 
% % Source signal as transducers vibration
% sourceSig = v0 * sin( 2 * pi * freq * kgrid.t_array );
% %source_signal = pressAmpl * sin(2*pi*freq*kgrid.t_array);
% 
% % Source matrices allocation
% source_pixels = find(source.u_mask);
% % source.ux = zeros(length(source_pixels),Nt);
% % source.uy = zeros(length(source_pixels),Nt);
% source.ux = zeros(length(source_pixels),Nt);
% source.uy = zeros(length(source_pixels),Nt);
% source.uz = zeros(length(source_pixels),Nt);
% 
% %counter = 0;
% for n = 1:numOfEl
%    % pixels belonging to transducer n
%    idx = disc_indices{n};
% 
%     [ix,iy,iz] = ind2sub(size(disc_indices{n}),idx);
% 
%     xc = x_pos(n);
%     yc = y_pos(n);
% 
%     r_local = sqrt( (ix-xc).^2 + (iy-yc).^2 + (iz-cz).^2 );
% 
%     % preserve total emitted power
%     w = 0.5*(1 + cos(pi * r_local / gridTrRad));
%     w(r_local > gridTrRad) = 0;
% 
%     % Normalize so peak = 1 (v0 is already the peak velocity)
%     % w = w / sqrt(mean(w.^2));
%     w = w / max(w); %% NOT FULL POWER??
% 
%     dxc = cx - x_pos(n);
%     dyc = cy - y_pos(n);
%     normv = sqrt(dxc^2 + dyc^2);
%     ex = dxc/normv;
%     ey = dyc/normv;
%     sig = circshift(sourceSig, samplDelay(n));
%     [~,loc] = ismember(idx, source_pixels);
% 
%     % for k = 1:length(loc)
%         % source.ux(loc(k),:) = ex*w(k)*sig;
%         % source.uy(loc(k),:) = ey*w(k)*sig;
%         source.ux(loc,:) = nx * w .* sig;
%         source.uy(loc,:) = ny * w .* sig;
%         source.uz(loc,:) = 0;
%     % end
% end
% 
% % %% Sensor
% % sensor.mask = ones(Nx,Ny,Nz);
% %  sensor.record = {'p_max'};
% % 
% %sensor.mask = source.u_mask;
% sensor.mask = zeros(Nx,Ny,Nz);
% sensor.mask(cx,cy,cz) = 1;
% sensor.record = {'p'};
% 
% % create piston mask here
% %source.u_mask = source.u_mask | piston_mask;
% disp(nnz(source.u_mask));
% 
% disp(['x_pos = ', num2str(x_pos)]);
% disp(['y_pos = ', num2str(y_pos)]);
% disp(['Number of source points = ', num2str(nnz(source.u_mask))]);
% disp(['x_pos = ', num2str(x_pos)]);
% disp(['y_pos = ', num2str(y_pos)]);
% disp(['source points = ', num2str(nnz(source.u_mask))]);
% disp(['dt = ', num2str(kgrid.dt)]);
% disp(['Nt = ', num2str(length(kgrid.t_array))]);
% 
% %% Simulation
% %sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor);
% input_args = {'PlotSim', false, 'RecordMovie', false};
% 
% sensor_data = kspaceFirstOrder3D( kgrid, medium, source, sensor, input_args{:});
% 
% any(isnan(sensor_data.p(:)))
% any(isinf(sensor_data.p(:)))
% max(abs(sensor_data.p(:)))
% 
% p_focus = sensor_data.p;
% p_peak = max(abs(p_focus));
% p_rms = rms(p_focus);
% 
% disp('_______');
% disp('peak and rms pressure value in focus [kPa]');
% 
% disp(p_peak/1000);
% disp(p_rms/1000);
% figure(13);  clf;
% t_ms = kgrid.t_array * 1e3;   % convert s -> ms
% titleMode='Focused Acoustic Pressure at Array Center (Finite-Size Model)';
% plot(t_ms, p_focus/1000, 'LineWidth', 2);
% grid on;
% xlabel('Time [ms]');
% ylabel('Pressure [kPa]');
% title(titleMode);
% 
% 
% % %% Visualization max field
% % p_max = reshape(sensor_data.p_max,Nx,Ny,Nz);
% % figure(7);
% % imagesc(p_max/1000);
% % axis image;
% % colorbar;
% % colormap(gray);
% % %caxis([0 7000]);
% % title('Maximum acoustic pressure [kPa] 8 transduccers water+steel+absorber');
% % set(gcf, 'Color', 'w');