function const = getPartCConstants()
% getPartCConstants Returns the constants given in Part C (Earth's variable rotation).

const.R   = 6378136.3;      % Radius of Earth [m]
const.M   = 5.9737e24;      % Mass of Earth [kg]
const.C   = 8.0365e37;      % Polar moment of inertia [kg m^2]
const.A   = 8.0102e37;      % (Average) equatorial moment of inertia [kg m^2]

const.K   = 1000 * (180 / pi) * 3600;   % [mas/rad]

const.days_per_year      = 365.25;      % Julian year [days]
const.sidereal_day_solar = 86164.0905 / 86400;   % Sidereal day [solar days]
end
