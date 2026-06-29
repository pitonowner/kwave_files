clear; %clc;

%% GRID
Nx = 640;
Ny = 640;
dx = 1e-3;
dy = 1e-3;

% For redusing simulation time
% Nx = 256;
% Ny = 256;
% dx = 2e-3;
% dy = 2e-3;

kgrid = kWaveGrid(Nx, dx, Ny, dy);
cx = Nx/2;
cy = Ny/2;

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 8;      % number of transducers
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diametr of transducer
potDiam = 0.45;

arrayRadius = potDiam / 2;
gridTrRad = round((trDiam/2)/dx);
radGrid = round(arrayRadius / dx);

powerEl = 100;   % 100 watts electrical power
effici = 0.3;    % 30% efficiency
powerEff = powerEl*effici;
genPower = powerEff*numOfEl;

%% MEDIUM
% Water
cAccWater = 1480;
watDencity = 1000;

% every grid point can have different material
medium.sound_speed = cAccWater * ones(Nx,Ny);
medium.density = watDencity * ones(Nx,Ny);

% attenuations
medium.alpha_coeff = 0.002 * ones(Nx,Ny);
medium.alpha_power = 2;

%% Steel pot
steel_c = 5912;   % stainless steel  type 304
steel_rho = 7834;
 wallThi = 0.0035;   % approximately
 wallThicDx = round( wallThi / dx );

outer_mask = makeDisc(Nx, Ny, cx, cy, radGrid + wallThicDx);
inner_mask = makeDisc(Nx, Ny, cx, cy, radGrid);
steel_mask = outer_mask - inner_mask;
steel_mask(steel_mask < 0) = 0;

% attenuations
steel_alpha = 0.5;   % dB/(MHz^2 cm)
 medium.sound_speed(steel_mask == 1) = steel_c;
 medium.density(steel_mask == 1) = steel_rho;
% Effective attenuation inside steel wall
medium.alpha_coeff(steel_mask == 1) = steel_alpha;

% Rubber absorber outside the wall
rubber_alpha = 10;   % dB/(MHz^2 cm)
rubber_cp  = 1600;
rubber_rho = 900;
absorber_width = 30;    % grid points??
outer_abs = makeDisc(Nx, Ny, cx, cy, radGrid + wallThicDx + absorber_width);
absorber_mask = outer_abs - outer_mask;
absorber_mask(absorber_mask < 0) = 0;

% rubber absorber attenuations
medium.sound_speed(absorber_mask==1) = rubber_cp;
medium.density(absorber_mask==1)     = rubber_rho;
medium.alpha_coeff(absorber_mask==1) = rubber_alpha;

%% ARC GEOMETRY
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

%% TIME ARRAY
%kgrid.makeTime(medium.sound_speed);
%t_end = 2e-4;
t_end = 15e-4;   % simulation time

kgrid.makeTime(medium.sound_speed, [], t_end);

% x_pos = round(cx + radGrid*cos(angles));
% y_pos = round(cy + radGrid*sin(angles));
r_source = radGrid + wallThicDx + gridTrRad;
x_pos = round(cx + r_source*cos(angles));
y_pos = round(cy + r_source*sin(angles));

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

figure(1);
water_mask = inner_mask;
imagesc( 1*water_mask + 4*source.u_mask ); %+ 2*steel_mask + 3*absorber_mask + 4*source.u_mask
axis image;
colorbar;
title('1=water, 2=steel, 3=absorber, 4=transducer');
colormap(gray);

%effSq = pi * ( trDiam / 2 )^2 * numOfEl;   % total emitting area  
%soundInt = genPower / effSq;               % W/m^2
%pressAmpl = sqrt( 2 * watDencity * cAccWater * soundInt );

% ACTIVE TRANSDUCER AREA
S = pi * (trDiam/2)^2;

% ACOUSTIC INTENSITY I = P/S
I = powerEff / S;

% SURFACE VELOCITY AMPLITUDE
% Plane-wave relation:
% I = (1/2) * rho * c * v0^2
% therefore: v0 = sqrt(2*I/(rho*c))
v0 = sqrt(2 * I / (watDencity * cAccWater));
% v0 = 0.00355; %% ???????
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
tau = R / medium.sound_speed(cx,cy);
tau = max(tau) - tau;
samplDelay = round(tau / kgrid.dt);

%% SOURCE SIGNAL
% ASSIGN SOURCE SIGNAL
Nt = length(kgrid.t_array);   % Number of time samples

% Source signal as transducers vibration
sourceSig = v0 * sin( 2 * pi * freq * kgrid.t_array );
%source_signal = pressAmpl * sin(2*pi*freq*kgrid.t_array);

% Source matrices allocation
source_pixels = find(source.u_mask);
source.ux = zeros(length(source_pixels),Nt);
source.uy = zeros(length(source_pixels),Nt);

%counter = 0;
for n = 1:numOfEl
   % pixels belonging to transducer n
   idx = find(disc_masks{n});

    [rows, cols] = find(disc_masks{n});

    xc = x_pos(n);
    yc = y_pos(n);

    r_local = sqrt((rows-xc).^2 + (cols-yc).^2);

    % preserve total emitted power
    w = 0.5*(1 + cos(pi * r_local / gridTrRad));
    w(r_local > gridTrRad) = 0;

    % Normalize so peak = 1 (v0 is already the peak velocity)
    % w = w / sqrt(mean(w.^2));
    w = w / max(w); %% NOT FULL POWER??

    dxc = cx - x_pos(n);
    dyc = cy - y_pos(n);
    normv = sqrt(dxc^2 + dyc^2);
    ex = dxc/normv;
    ey = dyc/normv;
    sig = circshift(sourceSig, samplDelay(n));
    [~,loc] = ismember(idx, source_pixels);

    for k = 1:length(loc)
        source.ux(loc(k),:) = ex*w(k)*sig;
        source.uy(loc(k),:) = ey*w(k)*sig;
    end
end

% %% Sensor
sensor.mask = ones(Nx,Ny);
 sensor.record = {'p_max'};
% 
% sensor.mask = zeros(Nx,Ny);
% sensor.mask(cx,cy) = 1;
% sensor.record = {'p'};

% sensor.mask = zeros(Nx,Ny);
% sensor.mask(:, y_pos-20) = 1;
% sensor.record = {'p','u'};

%% Simulation
%sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor);
input_args = {'PlotSim', false, 'RecordMovie', false};

sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor, input_args{:});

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


%% Visualization max field
p_max = reshape(sensor_data.p_max,Nx,Ny);
figure(7);
imagesc(p_max/1000);
axis image;
colorbar;
colormap(gray);
%caxis([0 7000]);
title('Maximum acoustic pressure [kPa] 8 transduccers water+steel+absorber');
set(gcf, 'Color', 'w');

% p  = sensor_data.p;
% uy = sensor_data.uy;
% I_line = mean(p .* (-uy),2);
% P_sim = sum(I_line) * dx;
% figure(1);
% plot(I_line);
% grid on;
% xlabel('x index');
% ylabel('Intensity [W/m^2]');
% p_peak = max(abs(p))
% p_rms  = rms(p)

% source.p_mask = zeros(Nx,Ny);
% disc_masks = cell(1,numOfEl);
% 
% for n = 1:numOfEl
% 	disc_masks{n} = makeDisc(Nx, Ny, x_pos(n), y_pos(n), gridTrRad);
% 	source.p_mask = source.p_mask + disc_masks{n};
% end
% source.p_mask(source.p_mask > 0) = 1;

%source_positions = find(source.p_mask);
%num_source_points = length(source_positions); % Total number of source pixels

%source.p = zeros(num_source_points, Nt);   % Initialize source pressure matrix

%create normalized weights
% % weights_cell = cell(1,numOfEl);
% % Each transducer gets its own spatial weighting profile
% % for n = 1:numOfEl
% %     [rows, cols] = find(disc_masks{n});
% %     
% %     Current transducer center
% %     xc = x_pos(n);
% %     yc = y_pos(n);
% %     r_local = sqrt((rows - xc).^2 + (cols - yc).^2);
% %     
% %     Cosine apodization
% %     weights = 0.5 * (1 + cos(pi * r_local / gridTrRad));
% %     zero vibration outside piston radius  
% %     weights(r_local > gridTrRad) = 0;
% %     
% %     weights = weights / sqrt(sum(weights.^2)); % energy normalization
% %     weights = weights / max(weights);
% %     weights_cell{n} = weights;
%end

% label map
% all_labels = zeros(Nx,Ny);
% for n = 1:numOfEl
%   all_labels(disc_masks{n} > 0) = n;
% end
% normalization
 %  pixel_counter = zeros(1,numOfEl);

% for idx = 1:num_source_points
%    % Convert linear index to grid coordinates
%    [ix,iy] = ind2sub(size(source.p_mask), source_positions(idx));
%    transducer_id = all_labels(ix,iy);
%    % Apply focusing delay for current transducer
%    delayed_signal = circshift( source_signal, delay_samples(transducer_id));
%    
%    pixel_counter(transducer_id) = pixel_counter(transducer_id) + 1;
%    amp = weights_cell{transducer_id}( pixel_counter(transducer_id));
%    source.p(idx,:) = amp * delayed_signal;  % Assign weighted pressure signal to current pixel
%     %source.p(idx,:) = Tp * amp * delayed_signal;
% end