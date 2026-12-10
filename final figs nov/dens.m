% CALCULATING OF ABSORBER DENSITY
mRubber_g = 57.434; % gramm
wRubber_mm = 100;
rRubber_mm = 100;
hRubber_mm = 4;

mFoam_g = 12.095; % gramm
wFoam_mm = 100;
rFoam_mm = 100;
hFoam_mm = 13;

vRubber = ( wRubber_mm / 1000 ) *  ( rRubber_mm / 1000 ) *  ( hRubber_mm / 1000 ); % m^3
dencityRubber = ( mRubber_g / 1000 ) / vRubber; % kg/m^3
disp(dencityRubber);

vFoam = ( wFoam_mm / 1000 ) *  ( rFoam_mm / 1000 ) *  ( hFoam_mm / 1000 ); % m^3
dencityFoam = ( mFoam_g / 1000 ) / vFoam; % kg/m^3
disp(dencityFoam);