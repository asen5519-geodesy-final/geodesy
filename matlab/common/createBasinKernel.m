function [K_orig, K_smooth, K_CS, borderLatLon] = createBasinKernel(borderFile, lamRAD, phiRAD, R, N_max)
% createBasinKernel Generates binary and degree-N_max smoothed basin kernels.
%
% Inputs:
%   borderFile : Path to border coordinate file [lat, lon] in degrees
%   lamRAD     : [1 x N_lon] cell-centered longitudes [rad]
%   phiRAD     : [1 x N_lat] cell-centered latitudes [rad]
%   R          : Radius of Earth [m]
%   N_max      : Maximum spherical harmonic degree
%
% Outputs:
%   K_orig       : [N_lat x N_lon] binary mask (1 inside basin, 0 outside)
%   K_smooth     : [N_lat x N_lon] SH-expanded basin kernel up to N_max
%   K_CS         : SHBundle CS-format coefficients of the basin kernel
%   borderLatLon : [N x 2] raw [lat, lon] border coordinates for plotting

arguments
    borderFile (1,1) string
    lamRAD (1,:) double
    phiRAD (1,:) double
    R (1,1) double
    N_max (1,1) double
end

% Load [lat, lon] boundary coordinates
borderLatLon = readmatrix(borderFile);
bLat = borderLatLon(:, 1);
bLon = wrapTo180(borderLatLon(:, 2));

% Build 2D grid and match longitude range to [-180, 180] for polygon test
[LAM, PHI] = meshgrid(lamRAD, phiRAD);
gridLat = rad2deg(PHI);
gridLon = wrapTo180(rad2deg(LAM));

% Binary mask (1 inside basin, 0 outside)
K_orig = double(inpolygon(gridLon, gridLat, bLon, bLat));

% Global Spherical Harmonic Analysis up to N_max (cell-centered grid)
K_CS = gsha(K_orig, 'aq', 'cell', N_max);

% Synthesize degree-N_max smoothed kernel for visualization
K_smooth = gshs_grid(K_CS, lamRAD, phiRAD, R, ...
    'height', 0, 'max_lm', N_max, 'quant', 'none', 'sub_WGS84', false);
end
