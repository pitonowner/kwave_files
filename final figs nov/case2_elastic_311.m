clear; 
%clc;

%% GRID
Nx = 520;
Ny = 520;
dx = 1e-3;
dy = 1e-3;

% Nx = 384; %576;
% Ny = 384; %576;
% dx = 1.5e-3; %1e-3;
% dy = dx;

% For redusing simulation time
% Nx = 256;
% Ny = 256;
% dx = 2e-3;
% dy = 2e-3;

kgrid = kWaveGrid(Nx, dx, Ny, dy);
cx = floor(Nx/2) + 1;
cy = floor(Ny/2) + 1;

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 8;      %numOfEl = numlist(n);
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diametr of transduser
potDiam = 0.45;

arrayRadius = potDiam / 2;
gridTrRad = round((trDiam/2)/dx);
radGrid = round(arrayRadius / dx);
%powerEl = 100;    % 100 watts electrical power

%% STEEL POT GEOMETRY
wallThi = 0.0017;
wallThi = wallThi * 2; % double wall thickness for better grid
Rout = arrayRadius + wallThi;

% Physical coordinates
x_vec = kgrid.x_vec(:);
y_vec = kgrid.y_vec(:);
[Xxy, Yxy] = ndgrid(x_vec, y_vec);
Rxy = hypot(Xxy, Yxy);

% Interior water
inner_mask = Rxy <= arrayRadius;

% Outer circular boundary
outer_mask = Rxy <= Rout;

% Steel wall
steel_mask = outer_mask & ~inner_mask;

% Water mask
water_mask = inner_mask;

% % Optional absorber mask (geometry only)
% absorberWidth = 30*dx;
% absorber_mask = (Rxy > Rout) & (Rxy <= Rout + absorberWidth);


%% MEDIUM
% WATER PARAMETERS
waterCp = 1480;   % compressional speed
water_cs = 0;     % liquids do not support shear
waterRho = 1000;

% Raplacing with data from table for 304 []
steel_cp = 5759;   % longitudinal speed [m/s]
steel_cs = 3134;   % shear speed [m/s], approximate
steel_rho = 7880;  % density [kg/m^3]

% STEEL PARAMETERS
% steel_cp = 5912;   % longitudinal wave speed
% steel_cs = 3420;   % shear wave speed
% steel_rho = 7834;

% rubber_cp  = 1600;
% rubber_cs  = 100;
% rubber_rho = 900;

% MEDIUM MATRICES
medium.sound_speed_compression = waterCp * ones(Nx,Ny);
medium.sound_speed_shear = water_cs * ones(Nx,Ny);
medium.density = waterRho * ones(Nx,Ny);

% INSERT STEEL WALL
medium.sound_speed_compression(steel_mask==1) = steel_cp;
medium.sound_speed_shear(steel_mask==1) = steel_cs;
% steel_mask = zeros(Nx,Ny);
% absorber_mask = zeros(Nx,Ny);
medium.density(steel_mask==1) = steel_rho;

% medium.sound_speed_compression(absorber_mask==1) = rubber_cp;
% medium.sound_speed_shear(absorber_mask==1) = rubber_cs;
% medium.density(absorber_mask==1) = rubber_rho;

%% What is the value of ATTENUATIONS??
% define the absorption coefficients [dB/(MHz?2 cm)]
% Water
% medium.alpha_coeff_compression = 0.002 * ones(Nx,Ny);
% medium.alpha_coeff_shear = zeros(Nx,Ny);
%% Values of losses in steel - How to define??
% Steel
% medium.alpha_coeff_compression(steel_mask==1)=0.5;
% medium.alpha_coeff_shear(steel_mask==1)=2;

medium.alpha_coeff_compression = zeros(Nx,Ny);
medium.alpha_coeff_shear = zeros(Nx,Ny);

% Absorber
% medium.alpha_coeff_compression(absorber_mask==1) = 10;
% medium.alpha_coeff_shear(absorber_mask==1) = 50;

%% ARC GEOMETRY
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

%% TIME ARRAY
%kgrid.makeTime(medium.sound_speed);
t_end = 0.5e-3;
%t_end = 12e-4;   % simulation time

kgrid.makeTime( max(medium.sound_speed_compression(:)), [], t_end);
x_pos = round(cx + radGrid*cos(angles));
y_pos = round(cy + radGrid*sin(angles));

%% ARC-SHAPED TRANSDUCER SOURCE MASKS
% Transducer angular positions
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

% Angular coordinate of each XY grid point
thetaGrid = atan2(Yxy, Xxy);

% Outermost grid points belonging to the steel wall
outerSurfaceMask = steel_mask & (Rxy >= Rout - dx);

% Store individual curved source patches
patch_masks = cell(1, numOfEl);

% Combined source mask
source.u_mask = false(Nx, Ny);

for n = 1:numOfEl
   theta_n = angles(n);

   % Angular distance from this transducer
   dTheta = atan2( sin(thetaGrid - theta_n), cos(thetaGrid - theta_n));

   % Tangential distance along cylindrical wall
   u = Rout*dTheta;

   % 2D cross-section of the circular transducer aperture:
   inPatch = outerSurfaceMask & (u.^2 <= (trDiam/2)^2);
   patch_masks{n} = inPatch;

   % Add patch to combined source mask
   source.u_mask = source.u_mask | inPatch;
end

%% VISUALIZATION OF MATERIAL AND SOURCE MASKS
maskPlot = zeros(Nx, Ny);
maskPlot(water_mask) = 1;
maskPlot(steel_mask) = 2;
%maskPlot(absorber_mask) = 4;

% Source takes priority over steel
maskPlot(source.u_mask) = 3;
figure(2);
water_mask = inner_mask;
imagesc( 1*water_mask + 2*steel_mask  + 3*source.u_mask ); %+ 4*absorber_mask
axis image;
colorbar;
title('1=water, 2=steel, 3=transducer');
colormap(gray);
set(gcf, 'Color', 'w');

%% SOURCE SIGNAL
%v0 = 1e-3; % wall velocity [m/s]
% TRANSDUCER PHYSICAL PARAMETERS
% ACTIVE TRANSDUCER AREA
S = pi * (trDiam/2)^2;

% ACOUSTIC INTENSITY
% I = P/S
%I = powerEff / S;

% SURFACE VELOCITY AMPLITUDE
% Plane-wave relation:
% I = (1/2) * rho * c * v0^2
% therefore:
% v0 = sqrt(2*I/(rho*c))

%% Focusing delays
focus_x = cx;
focus_y = cy;

% Distance from transducer n to the focus point
for n = 1:numOfEl
    R( n ) = sqrt( ( ( x_pos( n ) - focus_x ) * dx )^2 + ( ( y_pos( n ) - focus_y ) * dy )^2 );
end

% Propagation time calculation
% tau = R / medium.sound_speed_compression(cx,cy);
% tau = max(tau) - tau;
% samplDelay = round(tau / kgrid.dt);

%% SOURCE SIGNAL
% ASSIGN SOURCE SIGNAL
Nt = length(kgrid.t_array);   % Number of time samples

%sourceSig = v0 * sin(2*pi*freq*kgrid.t_array);

%% SOURCE SIGNAL
wallDispAmp = 4.3814e-7;%0.2879e-6; %0.2773e-6;
%disp(v0);
v0 = 2*pi*freq*wallDispAmp;
t = kgrid.t_array;
% Three-cycle smooth ramp
%tRamp = 3/freq;
ramp = ones(size(t));
%iRamp = t < tRamp;
%ramp(iRamp) = 0.5 * (1 - cos(pi*t(iRamp)/tRamp));
sourceSig = single( v0 * sin(2*pi*freq*t) .* 1); %ramp
fprintf('Velocity amplitude: %.5f m/s\n', v0);
%fprintf('Ramp duration: %.2f us\n', tRamp*1e6);

%source.u_mode = 'dirichlet';
% again diricjle cause strange result not something else?

%% SOURCE VELOCITY ASSIGNMENT
Nt = length(kgrid.t_array);

% Source points in MATLAB linear indexing order
source_pixels = find(source.u_mask);
nSource = numel(source_pixels);
source.ux = zeros(nSource, Nt, 'single');
source.uy = zeros(nSource, Nt, 'single');

% All transducers are at equal radius and focus at the center.
xTr = Rout*cos(angles);
yTr = Rout*sin(angles);

% Rfocus = hypot(xTr, yTr);
% tau = (max(Rfocus) - Rfocus)/waterCp;
% samplDelay = round(tau/kgrid.dt);

% Assign local inward radial velocity to each patch
for n = 1:numOfEl
    idx = find(patch_masks{n});

    % Map individual patch indices to combined source array
    [~, loc] = ismember(idx, source_pixels);

    % Grid indices
    [ix, iy] = ind2sub([Nx, Ny], idx);

    % Physical coordinates
    xLocal = x_vec(ix);
    yLocal = y_vec(iy);

    % Local radial inward normal
    rLocal = hypot(xLocal, yLocal);
    nxLocal = -xLocal ./ rLocal;
    nyLocal = -yLocal ./ rLocal;

    % all transducers should be excited in phase
    sig = sourceSig;

    % Assign local normal velocity
    source.ux(loc,:) = bsxfun( @times, single(nxLocal), single(sig));
    source.uy(loc,:) = bsxfun( @times, single(nyLocal), single(sig));
end

%% Sensor
% sensor.mask = false(Nx, Ny);
% % Single sensor at the pot center
% sensor.mask(cx, cy) = true;

sensor.mask = water_mask;
%sensor.record = {'u'};
sensor.record = {'p_max', 'p_min'};
% Record instantaneous pressure, not temporal maximum
  %sensor.record = {'p'};

%% Simulation
%sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor);
%input_args = { 'PlotSim', true, 'RecordMovie', true, 'MovieName', 'acousticField',...
%    'MovieProfile', 'Motion JPEG AVI', 'PlotScale', 'auto'};

input_args = { ...
    'PlotSim', false, ...
    'RecordMovie', false, ...
    'DataCast', 'single', ...
    'PMLInside', false, ...
    'PMLSize', 20, ...
    'PMLAlpha', 2 ...
};

 %sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor, input_args{:});
 sensor_data = pstdElastic2D( kgrid, medium, source, sensor, input_args{:});
 
% % %  %
%Reconstruct the full 2D pressure matrix
%Insert recorded pressure values at water locations
Pabs2DVec = max( abs(double(sensor_data.p_max(:))), abs(double(sensor_data.p_min(:))) );
Pabs2D = nan(Nx,Ny);
Pabs2D(water_mask) = Pabs2DVec;
fprintf('2D global maximum: %.2f kPa\n', max(Pabs2DVec)/1000);

figure(25);
imagesc(x_vec*1e3, y_vec*1e3, Pabs2D'/1000);
set(gca,'YDir','normal');
axis image;
xlabel('x [mm]');
ylabel('y [mm]');
title('2D maximum absolute pressure [kPa]');
colormap(gray);
%caxis([100 6000]);
colorbar;

% p_focus = sensor_data.p;
% p_peak = max(abs(p_focus));
% p_rms = rms(p_focus);
% 
% disp('_______');
% disp('peak and rms pressure value in focus [kPa]');
% 
% disp(p_peak/1000);
% disp(p_rms/1000);
% t_ms = kgrid.t_array * 1e3;   % convert s -> ms
% figure(6);  clf;
% titleMode='Focused Acoustic Pressure at Array Center (Finite-Size Model)';
% plot(t_ms, p_focus/1000, 'LineWidth', 2);
% grid on;
% xlabel('Time [ms]');
% ylabel('Pressure [kPa]');
% title(titleMode);