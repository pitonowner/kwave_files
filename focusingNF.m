clear;

%% PARAMETERS
% Choosing between field in XY plane (X=0) and YD plane (X=Y=D/sqrt(2))
% mode=1 - YZ plane, X = 0; 
% mode=2 - YD diagonal plane, X=Y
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
Ny = paramArray(9); 
Nz = paramArray(10);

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
%normalVec = repmat([0;0;1], 1, numOfAnt); % check what will change if array not in XY plane!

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
d = linspace( y_range( 1 ), y_range( 2 ), Ny );
z = linspace( z_range( 1 ), z_range( 2 ), Nz );

switch mode
   case 1
      % YZ plane
      y = d;
	  [Y,Z] = meshgrid( y, z );
      X = zeros(size(Y));   % same scale as Y 
      coordPlot = y;
      dbTresh = 20;
      numDiagFig = 21;
   case 2
      % YD plane (diagonal cut)
      [D,Z] = meshgrid( d, z );
      Y = D / sqrt(2);
      X = Y;
      coordPlot = d;
      dbTresh = 30;
      numDiagFig = 22;
end

%% Computing complex contribution of each antenna n at r0
g = compute_g( rnVector, r0Vec, k, m, numOfAnt );

%% PHASE SELECTION 
phi0 = 2 * pi * rand( 1, numOfAnt );                     % random initial phases
options = optimset( 'Display', 'off', 'MaxIter', ...
    25000, 'TolX', 1e-8, 'TolFun', 1e-10 );              % optimization settings
phiAnalyt = - angle( g );                                % analytical solution

% Numerical optimization
phiOpt = fminsearch( @( phi )objective( phi, g ), phi0, options);
wRand = exp( 1j * phi0 );
wOpt = exp( 1j * phiOpt );
wAnalyt = exp( 1j * phiAnalyt );

% Showing the difference between optimization and analytical solution
%figure( 10 ); plot( wrapToPi( phiOpt - phiAnalyt ) ); title( 'Phase difference' )
disp( mean( wrapToPi( phiOpt - phiAnalyt ) ) );

%% SUM FIELD
acPress = compute_field( X, Y, Z, rnVector, wOpt, k, m, numOfAnt );
acPressAnalyt = compute_field( X, Y, Z, rnVector, wAnalyt, k, m, numOfAnt );
%acPressRand = compute_field( X, Y, Z, rnVector, wRand, k, m, numOfAnt );

%% VISUALIZATION 
% Finding maximum for normalization
acPresMax = max( [abs( acPress( : ) ); abs( acPressAnalyt( : ) )] ); 

figure( 14 ); subplot( 2, 1, 1 );
imagesc( coordPlot, z, 20*log10( abs(acPress)/ acPresMax ) );
axis xy; 
xlabel( 'y' ); 
ylabel( 'z' ); 

switch mode
   case 1
      xlabel( 'y' ); 
      arrayVec = ynVec;
      title( {'Total acoustic field focused at the observation point';...
         sprintf( 'Focus point z = %.3f m', rz0 )} );
   case 2
      xlabel( 'd' ); 
      arrayVec = sqrt(2)*ynVec;
      title( {'Total acoustic field in diagonal plane (x = y = d / \surd2)';...
         sprintf( 'Focus point z = %.3f m', rz0 )} );
end

caxis([-dbTresh 0]);
colormap( gray ); c = colorbar; c.Label.String = 'Normalized pressure magnitude [dB]';
hold on;
plot(r0Vec(2), r0Vec(3), 'r.', 'MarkerSize',15,'LineWidth',2, 'DisplayName', 'Focus point r_z_0');
plot(arrayVec, znVec, 'b.', 'MarkerSize', 15, 'LineWidth', 2, 'DisplayName', 'Array elements');
legend; hold off

subplot( 2, 1, 2 );
imagesc( coordPlot, z, 20*log10(abs( acPressAnalyt ) / acPresMax ) );
axis xy; ylabel( 'z' ); 

switch mode
   case 1
      xlabel( 'y' ); 
   case 2
      xlabel( 'd' ); 
end

title( 'Total acoustic field with analytical phase compensation (\phi_n = kR_n)' );
caxis([-dbTresh 0]);
colormap( gray ); c = colorbar; c.Label.String = 'Normalized pressure magnitude [dB]';
hold on;
plot(arrayVec, znVec, 'b.', 'MarkerSize', 15, 'LineWidth', 2, 'DisplayName', 'Array elements');
hold off;

%% Mixed visualization 
figure(numDiagFig);
hold on;

% normalize for visualization
Pplot = abs(acPress)/ acPresMax;

surf( X, Y, Z, 20*log10(Pplot), 'EdgeColor','none');
caxis([-dbTresh 0]);
colormap( gray ); c = colorbar; c.Label.String = 'Normalized pressure magnitude [dB]';


colormap(gray);
shading interp;
plot3(xnVec, ynVec, znVec, ...
      'bo', 'MarkerFaceColor','b');
plot3(r0Vec(1), r0Vec(2), r0Vec(3), ...
      'ro', 'MarkerSize',10, 'LineWidth',2);
z_line = linspace(0, max(z), 100);

%plot3( zeros(size(z_line)), zeros(size(z_line)), z_line, 'k--', 'LineWidth',1.5);
xlabel('x');
ylabel('y');
zlabel('z');
title('2D Field (YZ slice) + Array + Focus');

view(3);
grid on;
axis tight;

%% 3D Acoustic Field Visualization (Isosurface)
figure(13); clf;

% Define 3D grid
y = d;   % in case of mode 2
x = y;   % symmetric grid
[threeDimX, threeDimY, threeDimZ] = meshgrid(x, y, z);

% Compute acoustic field (wOpt for calculated phases, wAnalyt for analytical)
acPress3D = compute_field( threeDimX, threeDimY, threeDimZ, rnVector, wOpt, k, m, numOfAnt );

% Normalize field in dB
acPressNorm = 20 * log10( abs( acPress3D ) / max( abs( acPress3D( : ) ) ) );

% Plot isosurface at selected level
level = -25;   % -25 dB treshold
surfField = isosurface(threeDimX, threeDimY, threeDimZ, acPressNorm, level);
xlabel('x'); ylabel('y'); zlabel('z'); 
title('Acoustic Field Isosurface (Normalized)');
hold on;

% Improve visualization appearance
patchIso = patch(surfField);
isonormals(threeDimX, threeDimY, threeDimZ, acPressNorm, patchIso);
set(patchIso, 'FaceColor', [0.2 0.7 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.8, 'DisplayName', 'Acoustic Field');

% Plot antenna array elements
plot3(xnVec, ynVec, znVec, 'bo', 'MarkerFaceColor','b','DisplayName', 'Array elements');

% Plot element radiation directions
arrowScale = lambda / 2;   % arrow length 
quiver3( xnVec, ynVec, znVec, zeros(size(xnVec)), zeros(size(ynVec)), ...
    arrowScale * ones(size(znVec)), 0, 'b', 'LineWidth', 1.2, 'MaxHeadSize', 1.5, ...
        'DisplayName', 'Element radiation directions'); 

% Plot focus point
plot3(r0Vec(1), r0Vec(2), r0Vec(3), 'ro', 'LineWidth',2,'DisplayName', 'Focus point');

legend('Location','northeastoutside');
grid on; view(3); hold off; camlight; lighting phong;

p_analytical = abs(sum(g .* exp(1j*phiAnalyt)));
p_opt = abs(sum(g .* exp(1j*phiOpt)));
disp(abs(p_opt - p_analytical))
