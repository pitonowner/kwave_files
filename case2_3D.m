clear; %clc;

%% GRID
Nx = 512;
Ny = 512;
Nz = 256;

dx = 1e-3;
dy = dx;
dz = dx;

kgrid = kWaveGrid(Nx,dx,Ny,dy,Nz,dz);
cx = Nx/2;
cy = Ny/2;
cz = Nz/2;

%% Transdusers
freq = 40000;     % 40 kHz frequency
numOfEl = 1;      % number of transducers
angleSpac = 18;   % angle distance between transducer [degrees]
trDiam = 0.055;   % diametr of transducer
potDiam = 0.45;

a = trDiam/2;
arrayRadius = potDiam / 2;
gridTrRad = round((trDiam/2)/dx);
radGrid = round(arrayRadius / dx);

powerEl = 100;   % 100 watts electrical power
effici = 0.3;    % 30% efficiency
powerEff = powerEl*effici;
%genPower = powerEff*numOfEl;

%% MEDIUM
% Water
cAccWater = 1480;
watDencity = 1000;

% every grid point can have different material
medium.sound_speed = cAccWater * ones(Nx,Ny,Nz);
medium.density = watDencity * ones(Nx,Ny,Nz);

% attenuations
% medium.alpha_coeff = 0.002 * ones(Nx,Ny,Nz);
% medium.alpha_power = 2;

% %% Steel pot
% steel_c = 5912;   % stainless steel  type 304
% steel_rho = 7834;
%  wallThi = 0.0035;   % approximately
%  wallThicDx = round( wallThi / dx );
% 
% outer_mask = makeBall(Nx, Ny, Nz, cx, cy, cz, radGrid + wallThicDx);
% inner_mask = makeBall(Nx, Ny, Nz, cx, cy, cz, radGrid);
% steel_mask = outer_mask - inner_mask;
% steel_mask(steel_mask < 0) = 0;
% 
% % attenuations
% steel_alpha = 0.5;   % dB/(MHz^2 cm)
%  medium.sound_speed(steel_mask == 1) = steel_c;
%  medium.density(steel_mask == 1) = steel_rho;
% % Effective attenuation inside steel wall
% medium.alpha_coeff(steel_mask == 1) = steel_alpha;
% 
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

%% ARC GEOMETRY
arcSize = angleSpac*(numOfEl - 1);
angles_deg = -(arcSize/2):angleSpac:(arcSize/2);
angles = deg2rad(angles_deg);

%% TIME ARRAY
%kgrid.makeTime(medium.sound_speed);
%t_end = 2e-4;
t_end = 5e-4;   % simulation time

kgrid.makeTime(medium.sound_speed, [], t_end);

% x_pos = round(cx + radGrid*cos(angles));
% y_pos = round(cy + radGrid*sin(angles));
r_source = radGrid  + gridTrRad; %+ wallThicDx

x_pos = round(cx + r_source*cos(angles));
y_pos = round(cy + r_source*sin(angles));
z_pos = cz;

%% SOURCE MASK
% Creating circular mask for every transducer
% disc_masks = cell(1,numOfEl);
% for n = 1:numOfEl
%     disc_masks{n} = makeBall(Nx,Ny,Nz, x_pos(n), y_pos(n), cz, gridTrRad);
% end

% One source mask for array
source.u_mask = zeros(Nx,Ny,Nz);

% allocate individual masks
disc_masks = cell(1,numOfEl);
[X,Y,Z] = ndgrid(1:Nx,1:Ny,1:Nz);

for n = 1:numOfEl

    % normal pointing toward focus
    nx = cx - x_pos(n);
    ny = cy - y_pos(n);

    norm_n = sqrt(nx^2 + ny^2);

    nx = nx/norm_n;
    ny = ny/norm_n;
    nz = 0;

    % tangent directions
    t1x = 0;
    t1y = 0;
    t1z = 1;

    t2x = -ny;
    t2y =  nx;
    t2z = 0;

    % relative coordinates
    DX = X - x_pos(n);
    DY = Y - y_pos(n);
    DZ = Z - z_pos;

    % coordinates inside piston plane
    u = DX*t2x + DY*t2y + DZ*t2z;
    v = DX*t1x + DY*t1y + DZ*t1z;

    % distance from piston centre in its plane
    rho = sqrt(u.^2 + v.^2);

    % distance from piston plane
    normal_dist = DX*nx + DY*ny + DZ*nz;

    % circular flat piston
    disc_masks{n} = (rho <= a/dx) & (abs(normal_dist) <= 0.5);

    source.u_mask = source.u_mask + disc_masks{n};
end

source.u_mask(source.u_mask > 0) = 1;
% for n = 1:numOfEl
%     source.u_mask = source.u_mask + disc_masks{n};
% end
% source.u_mask(source.u_mask>0)=1;

% figure(1);
% water_mask = inner_mask;
% imagesc( 1*water_mask + 4*source.u_mask ); %+ 2*steel_mask + 3*absorber_mask + 4*source.u_mask
% axis image;
% colorbar;
% title('1=water,  4=transducer'); %2=steel, 3=absorber,
% colormap(gray);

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
% source.ux = zeros(length(source_pixels),Nt);
% source.uy = zeros(length(source_pixels),Nt);
source.ux = zeros(length(source_pixels),Nt);
source.uy = zeros(length(source_pixels),Nt);
source.uz = zeros(length(source_pixels),Nt);

%counter = 0;
for n = 1:numOfEl
   % pixels belonging to transducer n
   idx = find(disc_masks{n});

    [ix,iy,iz] = ind2sub(size(disc_masks{n}),idx);

    xc = x_pos(n);
    yc = y_pos(n);

    r_local = sqrt( (ix-xc).^2 + (iy-yc).^2 + (iz-cz).^2 );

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

    % for k = 1:length(loc)
        % source.ux(loc(k),:) = ex*w(k)*sig;
        % source.uy(loc(k),:) = ey*w(k)*sig;
        source.ux(loc,:) = nx * w .* sig;
        source.uy(loc,:) = ny * w .* sig;
        source.uz(loc,:) = 0;
    % end
end

% %% Sensor
% sensor.mask = ones(Nx,Ny,Nz);
%  sensor.record = {'p_max'};
% 
%sensor.mask = source.u_mask;
sensor.mask = zeros(Nx,Ny,Nz);
sensor.mask(cx,cy,cz) = 1;
sensor.record = {'p'};

% create piston mask here
%source.u_mask = source.u_mask | piston_mask;
disp(nnz(source.u_mask));

disp(['x_pos = ', num2str(x_pos)]);
disp(['y_pos = ', num2str(y_pos)]);
disp(['Number of source points = ', num2str(nnz(source.u_mask))]);
disp(['x_pos = ', num2str(x_pos)]);
disp(['y_pos = ', num2str(y_pos)]);
disp(['source points = ', num2str(nnz(source.u_mask))]);
disp(['dt = ', num2str(kgrid.dt)]);
disp(['Nt = ', num2str(length(kgrid.t_array))]);

%% Simulation
%sensor_data = kspaceFirstOrder2D( kgrid, medium, source, sensor);
input_args = {'PlotSim', false, 'RecordMovie', false};

sensor_data = kspaceFirstOrder3D( kgrid, medium, source, sensor, input_args{:});

any(isnan(sensor_data.p(:)))
any(isinf(sensor_data.p(:)))
max(abs(sensor_data.p(:)))

p_focus = sensor_data.p;
p_peak = max(abs(p_focus));
p_rms = rms(p_focus);

disp('_______');
disp('peak and rms pressure value in focus [kPa]');

disp(p_peak/1000);
disp(p_rms/1000);
figure(13);  clf;
t_ms = kgrid.t_array * 1e3;   % convert s -> ms
titleMode='Focused Acoustic Pressure at Array Center (Finite-Size Model)';
plot(t_ms, p_focus/1000, 'LineWidth', 2);
grid on;
xlabel('Time [ms]');
ylabel('Pressure [kPa]');
title(titleMode);


% %% Visualization max field
% p_max = reshape(sensor_data.p_max,Nx,Ny,Nz);
% figure(7);
% imagesc(p_max/1000);
% axis image;
% colorbar;
% colormap(gray);
% %caxis([0 7000]);
% title('Maximum acoustic pressure [kPa] 8 transduccers water+steel+absorber');
% set(gcf, 'Color', 'w');