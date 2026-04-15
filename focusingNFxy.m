clear;

%% PARAMETERS
% Choosing between field in XY plane near origin (Z=lambda/10) and XY plane (Z=r0)
% mode=1 - Z-->0; mode=2 - Z=r0
mode = 2;

% Reading from file
fileID = fopen('parameters.txt','r');
formatSpec = '%f';
paramArray = fscanf(fileID,formatSpec);
fclose(fileID);

% paramArray[10]
% 1 - frequency [Hz], 2 - speed of sound, 3 - m in cos^m(theta)
% 4 - number of Array elements along X, 5,6 - y_range
% 7,8 - z_range, 9,10 - Ny,Nz resolution

freq = paramArray(1);
cWater = paramArray(2);	  % speed of sound in water 1480 m/s, 343 m/s in air
m = paramArray(3);

% Array geometry 
Nx_arr = paramArray(4);   % number of elements along X

% Grid
y_range = [paramArray(5), paramArray(6)];
z_range = [paramArray(7), paramArray(8)];

% resolution
yRes = paramArray(9); 
zRes = paramArray(10);

%% Computed parameters
lambda = cWater / freq;   % wavelength  
k = 2 * pi / lambda;      % wavenumber
Ny_arr = Nx_arr;          % square array

% Total number of antenna elements
numOfAnt = Nx_arr * Ny_arr;
spacing = lambda / 2;

%% Creating symmetric grid centered at origin
xCoord = ( ( 0:Nx_arr - 1 ) - ( Nx_arr - 1 ) / 2 ) * spacing;
yCoord = ( ( 0:Ny_arr - 1 ) - ( Ny_arr - 1 ) / 2 ) * spacing;
arraySizeD = ( Nx_arr - 1 ) * spacing;
[xAntGrid, yAntGrid] = meshgrid( xCoord, yCoord );

% Position vectors of all antennas
xnVec = xAntGrid( : )';     
ynVec = yAntGrid( : )';
znVec = zeros( 1, length( xnVec ) );
rnVector = [xnVec; ynVec; znVec];

% Observation point axis Z
rz0 = 2 * lambda;                            % point in the Near field
FraunhDist = ( 2 * arraySizeD^2) / lambda;   % Fraunhofer distance

% Testing if we are in the near field zone (lambda/2pi < rz0 < FraunhDist)
if ( rz0 >= FraunhDist ) || ( rz0 <= ( lambda / ( 2 * pi ) ) )
   warning( 'rz0 must be in the Near field' )
end

% Observation point vector
r0Vec = [0; 0; rz0];

%% Visualization grid 
x = linspace( y_range( 1 ), y_range( 2 ), yRes );
y = linspace( y_range( 1 ), y_range( 2 ), zRes );
[X, Y] = meshgrid(x, y);
switch mode
    case 1
        %Z = zeros(size(X));
        Z = 0.1*lambda * ones(size(X));
    case 2
        Z = rz0 * ones(size(X));
end

%% Computing complex contribution of each antenna n at r0
g = compute_g( rnVector, r0Vec, k, m, numOfAnt );

%% PHASE SELECTION 
phi0 = 2 * pi * rand( 1, numOfAnt );                   % random initial phases
options = optimset( 'Display', 'off', 'MaxIter', ...
    5000, 'TolX', 1e-8, 'TolFun', 1e-10 );             % optimization settings
phiAnalyt = - angle( g );                              % analytical solution

% Numerical optimization
phiOpt = fminsearch( @( phi )objective( phi, g ), phi0, options);
wRand = exp( 1j * phi0 );
wOpt = exp( 1j * phiOpt );
wAnalyt = exp( 1j * phiAnalyt );

%% SUM FIELD
acPress = compute_field( X, Y, Z, rnVector, wOpt, k, m, numOfAnt );
acPressAnalyt = compute_field( X, Y, Z, rnVector, wAnalyt, k, m, numOfAnt );

%% VISUALIZATION 
% Finding maximum for normalization
acPresMax = max( [abs( acPress( : ) ); abs( acPressAnalyt( : ) )] ); 
dbTresh = -30;
figure( 15 ); subplot( 2, 1, 1 );
imagesc( x, y, 20*log10( abs(acPress)/ acPresMax ) );
axis xy; 
caxis([dbTresh 0]);
title( {'Total acoustic field focused at the observation point';sprintf( 'Focus point z = %.3f m', rz0 )} );
colormap( gray ); c = colorbar; c.Label.String = 'Normalized pressure magnitude [dB]';
hold on;

switch mode
    case 1
        plot3( xnVec,  ynVec, zeros(size(xnVec)), 'b.', 'MarkerSize', 15, 'LineWidth', 2, 'DisplayName', 'Array elements');
    case 2
        plot3(r0Vec(1), r0Vec(2),r0Vec(3), 'r.', 'MarkerSize',15,'LineWidth',2, 'DisplayName', 'Focus point r_z_0');
end

legend; hold off

subplot( 2, 1, 2 );
imagesc( x, y, 20*log10(abs( acPressAnalyt ) / acPresMax ) );
axis xy; xlabel('x'); ylabel('y'); hold on;

switch mode
    case 1
        plot3( xnVec,  ynVec, zeros(size(xnVec)), 'b.', 'MarkerSize', 15, 'LineWidth', 2, 'DisplayName', 'Array elements');
    case 2
        plot3(r0Vec(1), r0Vec(2),r0Vec(3), 'r.', 'MarkerSize',15,'LineWidth',2, 'DisplayName', 'Focus point r_z_0');
end

title( 'Total acoustic field with analytical phase compensation (\phi_n = kR_n)' );
caxis([dbTresh 0]);
colormap( gray ); c = colorbar; c.Label.String = 'Normalized pressure magnitude [dB]';
hold off;