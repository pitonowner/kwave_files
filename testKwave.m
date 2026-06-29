clear; 
clc;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% mode 1 - point sources
% mode 2 - finite size transducers
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mode = 2;

%% GRID
Nx = 256;
Ny = 256;
dx = 2e-3;
dy = 2e-3;

kgrid = kWaveGrid(Nx, dx, Ny, dy);
cx = Nx/2;
cy = Ny/2;

%numlist = [1 4 8]; %n=3; %for n=1:3

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 8;      %numOfEl = numlist(n);
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;    % diametr of transduser

% if n==2 %  angleSpac=36; % end

arrayRadius = 0.45 / 2;
gridTrRad = round((trDiam/2)/dx);
radius_grid = round(arrayRadius / dx);

genPower = 100*numOfEl;   % 800 W

%% MEDIUM
% every grid point can have different material
cAccWater = 1480;
watDencity = 1000;
medium.sound_speed = cAccWater * ones(Nx,Ny);
medium.density = watDencity * ones(Nx,Ny);

% attenuations
medium.alpha_coeff = 0.002;  % normal water, no cavitation
medium.alpha_power = 2;

%effCoeff = 0.6; % HOW TO CALCULATE?
%effPower = effCoeff * genPower;

switch mode
    case 1
       effSq = 2 * pi * (arrayRadius)^2; % WHAT TO USE HALF SPHERE OR REAL TRANSDUSERS SIZES?
    case 2
       effSq = pi * (trDiam/2)^2 * numOfEl;   % total emitting area  
end

soundInt = genPower / effSq; % W/m^2
pressAmpl = sqrt( 2 * watDencity * cAccWater * soundInt );

%% Steel pot
steel_c = 5800;
steel_rho = 7800;
wallThi = 0.003;

wallThicDx = round(wallThi / dx);
outer_mask = makeDisc(Nx, Ny, cx, cy, radius_grid + wallThicDx);

inner_mask = makeDisc(Nx, Ny, cx, cy, radius_grid);
steel_mask = outer_mask - inner_mask;
steel_mask(steel_mask < 0) = 0;

% test
 medium.sound_speed(steel_mask == 1) = steel_c;
 medium.density(steel_mask == 1) = steel_rho;

%% ARC GEOMETRY
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

%% TIME ARRAY
%kgrid.makeTime(medium.sound_speed);
t_end = 7e-4;
%t_end = 12e-4;   % simulation time

kgrid.makeTime(medium.sound_speed, [], t_end);
x_pos = round(cx + radius_grid*cos(angles));
y_pos = round(cy + radius_grid*sin(angles));

%% SOURCE MASK
source.p_mask = zeros(Nx,Ny);
disc_masks = cell(1,numOfEl);

switch mode
   case 1
      % SOURCE MASK (POINT SOURCES)
      source.p_mask = zeros(Nx,Ny);
      for n = 1:numOfEl
         source.p_mask(x_pos(n), y_pos(n)) = 1;
      end
   case 2
      for n = 1:numOfEl
         disc_masks{n} = makeDisc(Nx, Ny, x_pos(n), y_pos(n), gridTrRad);
         source.p_mask = source.p_mask + disc_masks{n};
      end
      source.p_mask(source.p_mask > 0) = 1;
end

%% SOURCE SIGNAL
source_signal = pressAmpl * sin(2*pi*freq*kgrid.t_array);

%% DELAY
focus_x = cx;
focus_y = cy;

for n = 1:numOfEl
    R( n ) = sqrt( ( ( x_pos( n ) - focus_x ) * dx )^2 + ( ( y_pos( n ) - focus_y ) * dy )^2 );
end

tau = R / medium.sound_speed(cx,cy);
tau = max(tau) - tau;
delay_samples = round(tau / kgrid.dt);

%% ASSIGN SOURCE SIGNAL
source_positions = find(source.p_mask);
num_source_points = length(source_positions);
Nt = length(kgrid.t_array);
source.p = zeros(num_source_points, Nt);

switch mode
    case 1   % POINT SOURCES
        for idx = 1:num_source_points
            [ix,iy] = ind2sub(size(source.p_mask), source_positions(idx));

            % identify source number
            transducer_id = find(x_pos == ix & y_pos == iy);
            delayed_signal = circshift( source_signal, delay_samples(transducer_id));
            source.p(idx,:) = delayed_signal;
        end
    case 2   % FINITE-SIZE TRANSDUCERS
        % label map
        all_labels = zeros(Nx,Ny);
        for n = 1:numOfEl
            all_labels(disc_masks{n} > 0) = n;
        end
        for idx = 1:num_source_points
            [ix,iy] = ind2sub(size(source.p_mask), source_positions(idx));
            transducer_id = all_labels(ix,iy);
            delayed_signal = circshift( source_signal, delay_samples(transducer_id));
            % normalize by transducer emitting area
            num_pixels = nnz(disc_masks{transducer_id});
            source.p(idx,:) = delayed_signal / sqrt(num_pixels);
        end
end

%% Sensor
 sensor.mask = ones(Nx,Ny);
 sensor.record = {'p_max'};
 
% sensor.mask = zeros(Nx,Ny);
% sensor.mask(cx,cy) = 1;
% sensor.record = {'p'};

%% Simulation
%sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor);
input_args = { 'PlotSim', true, 'RecordMovie', true, 'MovieName', 'acousticField',...
    'MovieProfile', 'Motion JPEG AVI', 'PlotScale', 'auto'};

 sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor, input_args{:});
% p_focus = sensor_data.p;
% p_peak = max(abs(p_focus));
% p_rms = rms(p_focus);
% 
% disp('_______');
% disp('peak and rms pressure value in focus [kPa]');
% %disp(numOfEl); disp('elements');
% disp(p_peak/1000);
% disp(p_rms/1000);
% %end
% 
% switch mode
%    case 1
%       figure(1);  clf;
%       titleMode='Focused Acoustic Pressure at Array Center (Point Sources Model)';
%    case 2
%       figure(2);  clf;
%       titleMode='Focused Acoustic Pressure at Array Center (Finite-Size Model)';
% end
% plot(p_focus,'LineWidth',2);
% grid on;
% xlabel('Time Step');
% ylabel('Pressure [Pa]');
% title(titleMode);

%% Visualization max field
p_max = reshape(sensor_data.p_max, Nx, Ny);
p_dB = 20*log10(p_max / max(p_max(:)));
figure(8);
imagesc(p_dB);
axis image;
colormap(gray);
colorbar;
caxis([-20 0]);
title('Maximum pressure field');