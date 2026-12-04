%% ASEN5519 Project Part B2 Sander Cochran 11/28/2026
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));
addpath(genpath(fullfile(repoDir, 'matlab', 'shbundle-library')), '-end');

const = getPartBConstants;

%% 1. Plot annual TWS
tws_table = readtable(fullfile(dataDir, 'TWS_model_California.txt'), ...
    'Delimiter', {'\t', ' '}, ...
    'MultipleDelimsAsOne', true);

lon_u = unique(tws_table.longitude);
lat_u = unique(tws_table.latitude);

[~, colIdx] = ismember(tws_table.longitude, lon_u);
[~, rowIdx] = ismember(tws_table.latitude,  lat_u);

TWS_grid = NaN(numel(lat_u), numel(lon_u));
TWS_grid(sub2ind(size(TWS_grid), rowIdx, colIdx)) = tws_table.TWS_m_EWH;

lamRAD = deg2rad(lon_u);
phiRAD = deg2rad(lat_u);

% Plot
% Expand limits to include 3-deg buffer around California
bufLat = [min(lat_u) - 0.5, max(lat_u) + 0.5];
bufLon = [min(lon_u) - 0.5, max(lon_u) + 0.5];

borderLatLon = readmatrix(fullfile(dataDir, 'California_Border_Lat_long.txt'));

plotSpatialMap(lamRAD, phiRAD, TWS_grid, 'Annual TWS Model', ...
    'LatLim', bufLat, 'LonLim', bufLon, ...
    'BorderLatLon', borderLatLon, ...
    'ColorbarLabel', 'Annual TWS Amplitude [m EWH]', 'CLim', [0 5]);

%%
% Identify regions with largest annual TWS:
% The regions generally fall into two categories. By area, the largest
% annual TWS amplitudes are associated with California's mountain ranges,
% specifically the Sierra Nevada and Cascades. The TWS over the mountains
% varies by 0.6 m seasonally and is likely due to snow water equivalent
% that builds in the winter and melts in the summer.
% By magnitude, the largest annual TWS amplitudes are seen in California's
% resevoirs, some of the largest of which are Shasta Lake, Trinity Lake,
% and the San Luis Resevoir which are visible in the plot. All of those
% listed vary by over 1 m of EWH seasonally which is likely due to the
% change in surface water stored in the resevoir.
%% 2. GNSS vertical deformation
% Load gnss data
gnss_table = readtable(fullfile(dataDir, 'GPS_AnnualAmp_California.txt'), ...
    'Delimiter', {'\t', ' '}, ...
    'MultipleDelimsAsOne', true);

gps_lat = gnss_table.Latitude;
gps_lon = gnss_table.Longitude;
gps_amp_mm = gnss_table.AnnAmp_GNSS_mm;

% Create lat lon limits
gnssLatLim = [min(gps_lat) - 0.5, max(gps_lat) + 0.5];
gnssLonLim = [min(gps_lon) - 0.5, max(gps_lon) + 0.5];

plotSpatialScatter(gps_lat, gps_lon, gps_amp_mm, 25, ...
    'Annual GNSS Vertical Deformation Amplitude', ...
    'LatLim', gnssLatLim, 'LonLim', gnssLonLim, ...
    'BorderLatLon', borderLatLon, ...
    'ColorbarLabel', 'Annual Vertical Amplitude [mm]');

% Extract min and max amplitude
min_amp = min(gps_amp_mm);
max_amp = max(gps_amp_mm);
fprintf('GNSS annual deformation amplitude range: %.2f to %.2f mm, (%.2f mm).\n', ...
    min_amp, max_amp, max_amp-min_amp);

%%
% The regions with the largest annual vertical deformation amplitudes are
% the parts of northern California near the water storage resevoirs like
% Shasta and Trinity Lakes and along the Sierra Nevada and Cascade
% Mountains which is consistent with where the maximum annual TWS variation
% was seen.
%% 3. Elastic vertical deformation via disk-load Green's function
% Load PREM Love numbers
PREM = importdata(fullfile(dataDir, 'PREM-LLNs-complete.dat'));
h = PREM.data(:, 2);
l = PREM.data(:, 3);
k = PREM.data(:, 4);
nmax = PREM.data(end-1, 1); % Last n entry before infinity

% Equivalent disk half-angle alpha [deg] for a 0.125 x 0.125 deg cell
% Area of cell = dLat * dLon * cos(lat); Area of disk = pi * alpha^2
dGrid   = 0.125;
lat_ref = mean(tws_table.latitude);
alpha_ref = sqrt((dGrid^2 * cosd(lat_ref)) / pi);  % ~0.063 deg

% Scale each cell's load by cos(lat)/cos(lat_ref) to preserve exact cell mass
w_eff = tws_table.TWS_m_EWH .* (cosd(tws_table.latitude) / cosd(lat_ref));

% Compute spherical angular distance theta [deg] between all 739 GNSS stations
% and all TWS grid cells
lat_g = deg2rad(gps_lat(:));           lon_g = deg2rad(gps_lon(:));
lat_t = deg2rad(tws_table.latitude)';  lon_t = deg2rad(tws_table.longitude)';

cos_theta = sin(lat_g) * sin(lat_t) + ...
            (cos(lat_g) * cos(lat_t)) .* cos(lon_g - lon_t);
cos_theta = max(-1, min(1, cos_theta));   % guard against floating-point > 1
theta_deg = rad2deg(acos(cos_theta));     % [739 x N_tws]

% Precompute unit-load vertical Green's function u_unit(theta) [mm per m EWH]
% Dense near 0 and around the disk edge (alpha ~ 0.063 deg)
theta_max = ceil(max(theta_deg(:)) + 0.5);
theta_lut = [0:0.001:0.25, 0.255:0.005:1, 1.02:0.02:5, 5.05:0.05:theta_max];
[u_unit, ~] = diskload(alpha_ref, 0, theta_lut, 1.0, 0, nmax, h, k, l);

% Interpolate Green's function and sum over all TWS cells
G_mat  = interp1(theta_lut, u_unit, theta_deg, 'pchip');
u_pred = G_mat * w_eff;                   % [739 x 1] in mm (negative = down)

% Convert to positive annual amplitude to compare with GNSS observations
u_pred_amp_mm = abs(u_pred);

%% Test sensitivity to exact disk radius scaling
% Use minimum and maximum possible radius instead of mean
alpha_south = sqrt((dGrid^2 * cosd(32)) / pi);
alpha_north = sqrt((dGrid^2 * cosd(42)) / pi);

[u_south, ~] = diskload(alpha_south, 0, theta_lut, 1.0, 0, nmax, h, k, l);
[u_north, ~] = diskload(alpha_north, 0, theta_lut, 1.0, 0, nmax, h, k, l);

% Scale w to preserve exact mass for each test radius
pred_south = abs(interp1(theta_lut, u_south, theta_deg, 'pchip') * ...
    (tws_table.TWS_m_EWH .* (cosd(tws_table.latitude) / cosd(32))));
pred_north = abs(interp1(theta_lut, u_north, theta_deg, 'pchip') * ...
    (tws_table.TWS_m_EWH .* (cosd(tws_table.latitude) / cosd(42))));

fprintf('Max diff vs alpha(32N): %.4f mm | RMS diff: %.4f mm\n', ...
    max(abs(u_pred_amp_mm - pred_south)), sqrt(mean((u_pred_amp_mm - pred_south).^2)));
fprintf('Max diff vs alpha(42N): %.4f mm | RMS diff: %.4f mm\n', ...
    max(abs(u_pred_amp_mm - pred_north)), sqrt(mean((u_pred_amp_mm - pred_north).^2)));

%% 4. Compare observed GNSS vs. TWS-predicted vertical deformation
diff_mm = gps_amp_mm - u_pred_amp_mm;   % Observed - Predicted [mm]

% Summary statistics
fprintf('\n--- B2.4 GNSS vs. TWS Model Comparison ---\n');
fprintf('Observed GNSS range:   [%.2f, %.2f] mm\n', min(gps_amp_mm), max(gps_amp_mm));
fprintf('Predicted TWS range:   [%.2f, %.2f] mm\n', min(u_pred_amp_mm), max(u_pred_amp_mm));
fprintf('Difference (Obs-Pred): [%.2f, %.2f] mm\n', min(diff_mm), max(diff_mm));
fprintf('Mean difference:        %.3f mm\n', mean(diff_mm));
fprintf('Std of differences:     %.3f mm\n', std(diff_mm));
fprintf('RMSE:                   %.3f mm\n', sqrt(mean(diff_mm.^2)));
fprintf('Correlation (r):        %.3f\n', corr(gps_amp_mm, u_pred_amp_mm));

% Shared colorbar limit for observed & predicted maps
ampMax = ceil(max([gps_amp_mm; u_pred_amp_mm]) * 2) / 2;   % round up to nearest 0.5 mm
sharedCLim = [0, ampMax];

% 1. Observed GNSS amplitude (on shared scale)
plotSpatialScatter(gps_lat, gps_lon, gps_amp_mm, 25, ...
    'Observed GNSS Annual Vertical Amplitude', ...
    'LatLim', gnssLatLim, 'LonLim', gnssLonLim, ...
    'BorderLatLon', borderLatLon, ...
    'CLim', sharedCLim, ...
    'ColorbarLabel', 'Annual Vertical Amplitude [mm]');

% 2. TWS-model predicted amplitude (on shared scale)
plotSpatialScatter(gps_lat, gps_lon, u_pred_amp_mm, 25, ...
    'TWS-Predicted Annual Vertical Amplitude (Disk Load)', ...
    'LatLim', gnssLatLim, 'LonLim', gnssLonLim, ...
    'BorderLatLon', borderLatLon, ...
    'CLim', sharedCLim, ...
    'ColorbarLabel', 'Annual Vertical Amplitude [mm]');

% 3. Difference map (Observed - Predicted) with symmetric blue-white-red colormap
diffLim = ceil(max(abs(diff_mm)) * 2) / 2;
bwrCmap = makeDivergingBWR(256);

plotSpatialScatter(gps_lat, gps_lon, diff_mm, 25, ...
    'Annual Vertical Amplitude Difference (GNSS - TWS Model)', ...
    'LatLim', gnssLatLim, 'LonLim', gnssLonLim, ...
    'BorderLatLon', borderLatLon, ...
    'CLim', [-diffLim, diffLim], ...
    'Colormap', bwrCmap, ...
    'ColorbarLabel', 'Amplitude Difference [mm]');

% 4. Histogram of differences with Gaussian (Normal) fit overlay
mu_d  = mean(diff_mm);
sig_d = std(diff_mm);

figure('Color', 'w', 'Position', [150, 150, 750, 480]);
histogram(diff_mm, 30, 'Normalization', 'pdf', ...
    'FaceColor', [0.25 0.55 0.80], 'EdgeColor', 'w', ...
    'DisplayName', 'Observed - Predicted');
hold on;

x_fit = linspace(min(diff_mm) - 0.5, max(diff_mm) + 0.5, 300);
y_fit = normpdf(x_fit, mu_d, sig_d);
plot(x_fit, y_fit, 'r-', 'LineWidth', 2.2, ...
    'DisplayName', sprintf('Gaussian Fit (\\mu = %.2f, \\sigma = %.2f mm)', mu_d, sig_d));
xline(0, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Zero Difference');

grid on; box on;
xlabel('Vertical Amplitude Difference (GNSS - TWS Model) [mm]', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Probability Density [mm^{-1}]', 'FontSize', 12, 'FontWeight', 'bold');
title('Distribution of Annual Vertical Deformation Differences', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 11);
set(gca, 'FontSize', 12, 'FontWeight', 'bold');

%%
% The differences do appear to be a gaussian distribution.
% The largest differences between the TWS and GNSS vertical deformation
% appear to be in northern California, along the coast and individual
% outliers in the Sierra Nevada. The TWS model is only including California
% itself and the 3 deg buffer. This neglects the effects of loads outside
% of this region such as in the Pacific NW. The missing seasonal loads
% there may explain the positive (GNSS > TWS) deformation in northern
% California. Another possible source of error is that the TWS model is
% only giving an amplitude of the annual change. This method of summing
% disk loads with that peak amplitude is implicitly assuming all those
% loads are peaking at the same time which is not true. Snow peaks in the
% spring while resevoir loads will peak at a different time of year for
% example. This could cause some of the over estimation (TWS > GNSS) seen
% in the plot. Additional discrepancies could arise from approximating
% California's heterogeneous crust with the spherically symmetric PREM
% Earth model, unmodeled groundwater deformation, and local
% GNSS site or coastal loading effects.

%% Extra Credit 1: Annual Elastic Vertical Deformation from GRACE/GRACE-FO (2006-2021)
% Load monthly GRACE/GRACE-FO L2 TVG coefficients (mean-referenced)
[nm, delta_C, delta_S, t_grace] = loadGraceL2(fullfile(dataDir, 'GRACE_GRACE-FO_L2'), ...
    RefMode="mean", CacheFile=fullfile(dataDir, 'grace_l2_raw.mat'));

% Restrict to 2006-2021 to match the GNSS & TWS model period
idx_ec = (t_grace >= 2006) & (t_grace < 2022);
t_ec   = t_grace(idx_ec);
dC_ec  = delta_C(:, idx_ec);
dS_ec  = delta_S(:, idx_ec);
fprintf('\n--- Extra Credit 1: GRACE/GRACE-FO (2006-2021) ---\n');
fprintf('Using %d GRACE/GRACE-FO monthly solutions (%.3f to %.3f)\n', ...
    numel(t_ec), t_ec(1), t_ec(end));

% Fit linear trend + annual sinusoid
dt_ec = t_ec - t_ec(1);
A_ec  = createTrendAnnualMatrix(dt_ec, 1);

X_C = A_ec \ dC_ec';
X_S = A_ec \ dS_ec';

C_cos = X_C(3, :)';  S_cos = X_S(3, :)';
C_sin = X_C(4, :)';  S_sin = X_S(4, :)';

% Scale SH coefficients to elastic vertical deformation
[found, loc_n] = ismember(nm(:, 1), PREM.data(:, 1));
valid = found & (nm(:, 1) >= 2);   % degrees 0 & 1 are zero in GRACE L2

scale_sv_mm = zeros(size(nm, 1), 1);
h_n = PREM.data(loc_n(valid), 2);
k_n = PREM.data(loc_n(valid), 4);
scale_sv_mm(valid) = const.R * 1000 * (h_n ./ (1 + k_n));   % [mm]

% Convert scaled cos/sin coefficient vectors to SHBundle |C\S| format
SV_cos_CS = vec2cs(nm', (C_cos .* scale_sv_mm)', (S_cos .* scale_sv_mm)');
SV_sin_CS = vec2cs(nm', (C_sin .* scale_sv_mm)', (S_sin .* scale_sv_mm)');

% Synthesize at all 739 GNSS stations using gshs_ptw
lam_g_rad = deg2rad(gps_lon(:));
phi_g_rad = deg2rad(gps_lat(:));
N_max_ec  = max(nm(:, 1));

sv_cos_mm = gshs_ptw(SV_cos_CS, lam_g_rad, phi_g_rad, const.R, const.R, ...
    'max_lm', N_max_ec, 'quant', 'none', 'sub_WGS84', false);
sv_sin_mm = gshs_ptw(SV_sin_CS, lam_g_rad, phi_g_rad, const.R, const.R, ...
    'max_lm', N_max_ec, 'quant', 'none', 'sub_WGS84', false);

% Total annual amplitude [mm]
u_grace_amp_mm = hypot(sv_cos_mm, sv_sin_mm);

% Compare against GNSS observations (and print side-by-side with B2 TWS model)
diff_grace_mm = gps_amp_mm - u_grace_amp_mm;

fprintf('GRACE-predicted range: [%.2f, %.2f] mm\n', min(u_grace_amp_mm), max(u_grace_amp_mm));
fprintf('Diff (GNSS - GRACE):   [%.2f, %.2f] mm\n', min(diff_grace_mm), max(diff_grace_mm));
fprintf('Mean diff (GNSS-GRACE): %.3f mm | Std: %.3f mm | RMSE: %.3f mm | r: %.3f\n', ...
    mean(diff_grace_mm), std(diff_grace_mm), sqrt(mean(diff_grace_mm.^2)), ...
    corr(gps_amp_mm, u_grace_amp_mm));

% Plot GRACE-predicted amplitude and differences
plotSpatialScatter(gps_lat, gps_lon, u_grace_amp_mm, 25, ...
    'GRACE/GRACE-FO Predicted Annual Vertical Amplitude (2006-2021)', ...
    'LatLim', gnssLatLim, 'LonLim', gnssLonLim, ...
    'BorderLatLon', borderLatLon, ...
    'CLim', sharedCLim, ...
    'ColorbarLabel', 'Annual Vertical Amplitude [mm]');

diffGraceLim = ceil(max(abs(diff_grace_mm)) * 2) / 2;
plotSpatialScatter(gps_lat, gps_lon, diff_grace_mm, 25, ...
    'Annual Vertical Amplitude Difference (GNSS - GRACE/GRACE-FO)', ...
    'LatLim', gnssLatLim, 'LonLim', gnssLonLim, ...
    'BorderLatLon', borderLatLon, ...
    'CLim', [-diffGraceLim, diffGraceLim], ...
    'Colormap', bwrCmap, ...
    'ColorbarLabel', 'Amplitude Difference [mm]');

% Histogram of (GNSS - GRACE) differences
mu_g  = mean(diff_grace_mm);
sig_g = std(diff_grace_mm);

figure('Color', 'w', 'Position', [180, 180, 750, 480]);
histogram(diff_grace_mm, 30, 'Normalization', 'pdf', ...
    'FaceColor', [0.25 0.55 0.80], 'EdgeColor', 'w', ...
    'DisplayName', 'GNSS - GRACE');
hold on;
x_g = linspace(min(diff_grace_mm) - 0.5, max(diff_grace_mm) + 0.5, 300);
y_g = normpdf(x_g, mu_g, sig_g);
plot(x_g, y_g, 'r-', 'LineWidth', 2.2, ...
    'DisplayName', sprintf('Gaussian Fit (\\mu = %.2f, \\sigma = %.2f mm)', mu_g, sig_g));
xline(0, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Zero Difference');
grid on; box on;
xlabel('Vertical Amplitude Difference (GNSS - GRACE) [mm]', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Probability Density [mm^{-1}]', 'FontSize', 12, 'FontWeight', 'bold');
title('Distribution of Annual Vertical Deformation Differences (GNSS - GRACE)', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 11);
set(gca, 'FontSize', 12, 'FontWeight', 'bold');

fprintf('TWS vs. GRACE comparison: RMSE = %.3f mm | r = %.3f\n', ...
    sqrt(mean((u_pred_amp_mm - u_grace_amp_mm).^2)), ...
    corr(u_pred_amp_mm, u_grace_amp_mm));

%%
% GRACE and the TWS model are pretty much the same which isn't what I
% expected. The GRACE model makes up for some of the limitations of the TWS
% model. It is global, so the effects of loads outside the buffer are
% included. The GRACE dataset accounts for the seasonal phase where the
% different loads peak at different times of year. And the GRACE
% observations are "vertically integrated" as in it is all mass, so we
% groundwater storage that may have been missed by the TWS model is
% accounted for. This suggests that the spread seen in both error
% distributions is due to an effect neither the GRACE or TWS model is
% capturing.

function cmap = makeDivergingBWR(n)
% makeDivergingBWR Returns an [n x 3] blue-white-red diverging colormap.
    half = floor(n / 2);
    t1 = linspace(0, 1, half)';
    t2 = linspace(0, 1, n - half)';
    blueToWhite = [t1, t1, ones(size(t1))];
    whiteToRed  = [ones(size(t2)), 1 - t2, 1 - t2];
    cmap = [blueToWhite; whiteToRed];
end
