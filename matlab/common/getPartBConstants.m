function const = getPartBConstants()
% getPartBConstants Returns shared physical constants and 0.5-deg grid for Part B.

% Physical & geometric constants
const.rho_w           = 1000;         % Density of water [kg/m^3]
const.R               = 6378136.3;    % Radius of Earth [m]
const.M               = 5.9721683e24; % Mass of Earth [kg]
const.G               = 6.67430e-11;  % Gravitational constant [m^3/(kg*s^3)]
const.g               = 9.8;          % Acceleration due to gravity [m/s^2]

% Spherical harmonic and grid parameters
const.N_max           = 60;         % Maximum SH degree
const.grid_res_deg    = 0.5;        % Equi-angular grid resolution [deg]
const.grid_res_rad    = deg2rad(const.grid_res_deg);

% Cell-centered grid
d = const.grid_res_rad;
const.lamRAD = (d/2) : d : (2*pi - d/2);                 % [1 x 720]
const.phiRAD = (pi/2 - d/2) : -d : (-pi/2 + d/2);        % [1 x 360]
[const.LAM, const.PHI] = meshgrid(const.lamRAD, const.phiRAD); % [360 x 720]
end
