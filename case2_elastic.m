clear; 
%clc;

%% GRID
% Nx = 512;
% Ny = 512;
% dx = 1e-3;
% dy = 1e-3;

% For redusing simulation time
Nx = 256;
Ny = 256;
dx = 2e-3;
dy = 2e-3;

kgrid = kWaveGrid(Nx, dx, Ny, dy);
cx = Nx/2;
cy = Ny/2;

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 8;      %numOfEl = numlist(n);
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diametr of transduser
potDiam = 0.45;

arrayRadius = potDiam / 2;
gridTrRad = round((trDiam/2)/dx);
radGrid = round(arrayRadius / dx);

powerEl = 100;    % 100 watts electrical power
effici = 0.3; % 30% efficiency
powerEff = powerEl*effici;
genPower = powerEff*numOfEl;   % total power of all transducers

%% Steel pot
wallThi = 0.0035;
wallThicDx = round(wallThi / dx);
outer_mask = makeDisc(Nx, Ny, cx, cy, radGrid + wallThicDx);

inner_mask = makeDisc(Nx, Ny, cx, cy, radGrid);
steel_mask = outer_mask - inner_mask;
steel_mask(steel_mask < 0) = 0;

absorber_mask = makeDisc( Nx, Ny, cx, cy, radGrid + wallThicDx + 30) - outer_mask;
absorber_mask(absorber_mask<0) = 0;

%% MEDIUM
% WATER PARAMETERS
waterCp = 1480;   % compressional speed
water_cs = 0;     % liquids do not support shear
waterRho = 1000;

% STEEL PARAMETERS
steel_cp = 5912;   % longitudinal wave speed
steel_cs = 3420;   % shear wave speed
steel_rho = 7834;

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
medium.alpha_coeff_compression = 0.002 * ones(Nx,Ny);
medium.alpha_coeff_shear = zeros(Nx,Ny);
%% Values of losses in steel - How to define??
% Steel
medium.alpha_coeff_compression(steel_mask==1)=0.5;
medium.alpha_coeff_shear(steel_mask==1)=2;

% Absorber
% medium.alpha_coeff_compression(absorber_mask==1) = 10;
% medium.alpha_coeff_shear(absorber_mask==1) = 50;

%% ARC GEOMETRY
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

%% TIME ARRAY
%kgrid.makeTime(medium.sound_speed);
%t_end = 5e-3;
t_end = 12e-4;   % simulation time

kgrid.makeTime( max(medium.sound_speed_compression(:)), [], t_end);
x_pos = round(cx + radGrid*cos(angles));
y_pos = round(cy + radGrid*sin(angles));

%% SOURCE MASK
% Creating circular mask for every transducer
disc_masks = cell(1,numOfEl);
for n = 1:numOfEl
    disc_masks{n} = makeDisc(Nx,Ny, x_pos(n), y_pos(n), gridTrRad);
end

% One source mask for array
source.u_mask = zeros(Nx,Ny);
for n = 1:numOfEl
    source.u_mask = source.u_mask + disc_masks{n};
end
source.u_mask(source.u_mask>0)=1;

figure(2); clf;
imagesc(source.u_mask);
axis image;
colormap(gray);

%% SOURCE SIGNAL
%v0 = 1e-3; % wall velocity [m/s]
% TRANSDUCER PHYSICAL PARAMETERS
% ACTIVE TRANSDUCER AREA
S = pi * (trDiam/2)^2;

% ACOUSTIC INTENSITY
% I = P/S
I = powerEff / S;

% SURFACE VELOCITY AMPLITUDE
% Plane-wave relation:
% I = (1/2) * rho * c * v0^2
% therefore:
% v0 = sqrt(2*I/(rho*c))

v0 = sqrt(2 * I / (waterRho * waterCp));
disp('Surface velocity amplitude v0 [m/s]:');
disp(v0);

%% Focusing delays
focus_x = cx;
focus_y = cy;

% Distance from transducer n to the focus point
for n = 1:numOfEl
    R( n ) = sqrt( ( ( x_pos( n ) - focus_x ) * dx )^2 + ( ( y_pos( n ) - focus_y ) * dy )^2 );
end

% Propagation time calculation
tau = R / medium.sound_speed_compression(cx,cy);
tau = max(tau) - tau;
samplDelay = round(tau / kgrid.dt);

%% SOURCE SIGNAL
% ASSIGN SOURCE SIGNAL
Nt = length(kgrid.t_array);   % Number of time samples

% A_grid = nnz(source.u_mask)*dx*dy;
% A_phys = pi*(trDiam/2)^2;
% v0_corrected = v0 * sqrt(A_phys/A_grid);
% source_signal = v0_corrected * sin(2*pi*freq*kgrid.t_array);
sourceSig = v0 * sin(2*pi*freq*kgrid.t_array);

% Source matrices allocation
source_pixels = find(source.u_mask);
source.ux = zeros(length(source_pixels),Nt);
source.uy = zeros(length(source_pixels),Nt);

%counter = 0;
for n = 1:numOfEl
   % pixels belonging to transducer n
   idx = find(disc_masks{n});
    
   dxc = cx - x_pos(n);           % vector toward focus point
   dyc = cy - y_pos(n);
   normv = sqrt(dxc^2 + dyc^2);   % unit vector
   ex = dxc / normv;
   ey = dyc / normv;
   
   sig = circshift(sourceSig, samplDelay(n));   % delayed signal
   
   [~,loc] = ismember(idx, source_pixels);
   source.ux(loc,:) = repmat(ex * sig, length(loc), 1);
source.uy(loc,:) = repmat(ey * sig, length(loc), 1);
end
 
%% Sensor
% sensor.mask = zeros(Nx,Ny);
% sensor.mask(cx,cy) = 1;
% sensor.record = {'p'};
sensor.mask = ones(Nx,Ny);
sensor.record = {'p_max'};
sensor.record = {'p_max'};

%% Simulation
%sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor);
%input_args = { 'PlotSim', true, 'RecordMovie', true, 'MovieName', 'acousticField',...
%    'MovieProfile', 'Motion JPEG AVI', 'PlotScale', 'auto'};

input_args = {'PlotSim', false, 'RecordMovie', false};

 %sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor, input_args{:});
 sensor_data = pstdElastic2D( kgrid, medium, source, sensor, input_args{:});
 
% %  %
p_max = reshape(sensor_data.p_max,Nx,Ny);
figure(23);
imagesc(p_max/1000);
axis image;
colorbar;
colormap(gray);
caxis([0 7000]);
title('Maximum acoustic pressure [kPa]');
set(gcf, 'Color', 'w')
%%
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