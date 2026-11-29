%% ASEN5519 Project Part A3 Sander Cochran 11/28/2026
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));
addpath(genpath(fullfile(repoDir, 'matlab', 'shbundle-library')), '-end');

const = getPartAConstants;

%% 1. and 2. Load monthly SH coefficients, TVG referenced to average over
% whole period
[nm, delta_C, delta_S, t] = loadGraceL2(fullfile(dataDir, 'GRACE_GRACE-FO_L2'), ...
    RefMode="mean", CacheFile=fullfile(dataDir, 'grace_l2_raw.mat'));
fprintf('Loaded %d monthly solutions, %.3f to %.3f\n', numel(t), t(1), t(end));

%% 3. GIA Correction
% GSHA of the ICE6G-D geoid height rate grid -> GIA TVG trend coefficients
ncFile   = fullfile(dataDir, 'Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc');
gia_raw  = ncread(ncFile, 'GIA_geoid_rate_0km_smooth');   % [lon x lat], lat ascending
gia_grid = flipud(gia_raw');                               % [lat x lon], lat descending

GIA_N_CS = gsha(gia_grid, 'aq', 'cell', const.N_max);      % geoid rate coeffs [m/yr]
GIA_CS   = GIA_N_CS / const.R;                             % dimensionless [1/yr]

% CS format -> [n m] vectors aligned with the GRACE ordering
[C_gia_raw, S_gia_raw, nm_gia] = cs2vec(GIA_CS, false);
[found, loc] = ismember(nm, nm_gia', 'rows');
C_gia_rate = zeros(size(nm, 1), 1);
S_gia_rate = zeros(size(nm, 1), 1);
C_gia_rate(found) = C_gia_raw(loc(found));
S_gia_rate(found) = S_gia_raw(loc(found));

% GIA time series referenced to mean time, removed from GRACE TVG
[C_corr, S_corr] = applyGIACorrection(delta_C, delta_S, C_gia_rate, S_gia_rate, t, "mean");

%% Convert GIA-corrected TVG to EWH coefficients [m]
PREM_LLN = importdata(fullfile(dataDir, 'PREM-LLNs-complete.dat'));
n_love = PREM_LLN.data(:, 1);
k_love = PREM_LLN.data(:, 4);

[C_ewh, S_ewh] = tvg2ewh(nm, C_corr, S_corr, n_love, k_love, ...
    const.R, const.rho_ave, const.rho_w, Units="m");

%% 4. Compute and plot California basin kernel and basin-averaged mass
% change time series
[K_orig, K_smooth, K_CS, borderLatLon] = createBasinKernel( ...
    fullfile(dataDir, 'California_Border_Lat_long.txt'), ...
    const.lamRAD, const.phiRAD, const.R, const.N_max);

caliLat = [32, 42.5];
caliLon = [-125, -113.5];
plotSpatialMap(const.lamRAD, const.phiRAD, K_orig, ...
    'A3.4 California Basin Kernel (Original)', ...
    LatLim=caliLat, LonLim=caliLon, BorderLatLon=borderLatLon, CLim=[0, 1]);
plotSpatialMap(const.lamRAD, const.phiRAD, K_smooth, ...
    'A3.4 California Basin Kernel (SH Expansion to n = 60)', ...
    LatLim=caliLat, LonLim=caliLon, BorderLatLon=borderLatLon, CLim=[-0.2, 1.2]);

% Compute surface mass change in m EWH
[TWS_m, basinArea_km2] = computeBasinAverage(nm, C_ewh, S_ewh, K_CS, ...
    const.R, Units="m");

fprintf('California area from kernel K_00: %.0f km^2\n', basinArea_km2);

figure('Color', 'w');
plot(t, TWS_m, '.-', 'LineWidth', 1.2, ...
        'MarkerSize', 8, 'DisplayName', 'Basin kernel');
grid on; box on;
xlabel('Year');
ylabel('Mass change [m EWH]');
title('A3.4 California TWS Mass Change (GIA-corrected, ref. 2002-2025 mean)');
legend('Location', 'southwest');

%% 5. Describe the correlation between TWS and drought
% Yes, in general periods of longer and more severe drought correlate to
% declining TWS. Long periods of severe drought means surface and ground
% water storage is depleted without the precipitation needed to replace it.
% This means less water in TWS and therefore less mass on the surface for
% GRACE to observe. This correlation is especially obvious for the droughts
% from 2012-2016 and 2020-2022.

%% 6. Compute groundwater storage changes (Jan 2006 - Dec 2021)
wsFile = fullfile(dataDir, 'WaterStorage_California.txt');
[t_ws, SM, SWE, SWS] = loadWaterStorage(wsFile);

% 6A, 6B, 6C: Interpolate GRACE TWS onto the 192 water storage epochs,
% remove its 2006-2021 mean, and subtract SM + SWE + SWS
[TWS_2006_2021, GWS] = computeGroundwaterStorage(t, TWS_m, t_ws, SM, SWE, SWS);

% 12-month moving average of GWS to remove seasonal variability
GWS_smooth = movmean(GWS, 12);

fprintf('Aligned series length: %d months (%.4f to %.4f)\n', ...
    numel(t_ws), t_ws(1), t_ws(end));

%% 7. Generate required water storage and groundwater storage plots

% Plot 1: GRACE TWS together with SM, SWE, and SWS [m EWH]
figure('Color', 'w', 'Position', [100, 100, 950, 420]);
plot(t_ws, TWS_2006_2021, 'k-', 'LineWidth', 1.5, 'DisplayName', '\DeltaTWS (GRACE/GRACE-FO)');
hold on;
plot(t_ws, SM,  'Color', [0.00 0.45 0.74], 'LineWidth', 1.2, 'DisplayName', '\DeltaSM (Soil Moisture)');
plot(t_ws, SWE, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.2, 'DisplayName', '\DeltaSWE (Snow Water Equivalent)');
plot(t_ws, SWS, 'Color', [0.47 0.67 0.19], 'LineWidth', 1.2, 'DisplayName', '\DeltaSWS (Surface Water Storage)');
hold off;
grid on; box on;
xlim([2006, 2022]);
xlabel('Year');
ylabel('Water Storage Change [m EWH]');
title('A3.7 California Water Storage Components (2006-2021)');
legend('Location', 'southwest');

% Plot 2: Original GWS and 12-month moving average [m EWH]
figure('Color', 'w', 'Position', [120, 120, 950, 420]);
plot(t_ws, GWS, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.0, ...
    'DisplayName', '\DeltaGWS (Monthly)');
hold on;
plot(t_ws, GWS_smooth, 'b-', 'LineWidth', 2.0, ...
    'DisplayName', '\DeltaGWS (12-Month Moving Average)');
hold off;
grid on; box on;
xlim([2006, 2022]);
xlabel('Year');
ylabel('Groundwater Storage Change [m EWH]');
title('A3.7 California Groundwater Storage Change (2006-2021)');
legend('Location', 'southwest');

%% 8. Central Valley groundwater storage volume change [km^3] (2006-2021)
% Convert California-averaged GWS [m EWH] to total volume change [km^3]
% Note that the California basin area needs to be used since that is what
% the original TWS was computed over.
GWS_vol_km3        = GWS        * 1e-3 * basinArea_km2;
GWS_vol_smooth_km3 = GWS_smooth * 1e-3 * basinArea_km2;
% We are now assuming all this water came from the Central Valley.
% Note that we don't need the valley area needed, at least not yet.

% Estimate total 2006-2021 groundwater loss (two different checks)
% End point difference
loss_smooth_endpoints = GWS_vol_smooth_km3(end) - GWS_vol_smooth_km3(1);
% linear fit
p_vol = polyfit(t_ws - t_ws(1), GWS_vol_km3, 1);
loss_linear_fit = p_vol(1) * (t_ws(end) - t_ws(1));

fprintf('Central Valley GWS rate (linear fit, 2006-2021): %.2f km^3/yr\n', p_vol(1));
fprintf('Approx. GWS change (2006-2021, smoothed endpoints): %.1f km^3\n', loss_smooth_endpoints);
fprintf('Approx. GWS change (2006-2021, linear trend):       %.1f km^3\n', loss_linear_fit);

% Plot original and 12-month smoothed Central Valley GWS volume change
figure('Color', 'w', 'Position', [140, 140, 950, 420]);
plot(t_ws, GWS_vol_km3, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.0, ...
    'DisplayName', '\DeltaGWS Volume (Monthly)');
hold on;
plot(t_ws, GWS_vol_smooth_km3, 'b-', 'LineWidth', 2.0, ...
    'DisplayName', '\DeltaGWS Volume (12-Month Moving Average)');
hold off;
grid on; box on;
xlim([2006, 2022]);
xlabel('Year');
ylabel('Groundwater Storage Volume Change [km^3]');
title('A3.8 Central Valley Groundwater Storage Volume Change (2006-2021)');
legend('Location', 'southwest');
% This is identical to the height, just scaled into volume units as
% expected.

%% Helpers
function [t_ws, SM, SWE, SWS] = loadWaterStorage(filepath)
% loadWaterStorage Reads WaterStorage_California.txt [time, SM, SWE, SWS] in m EWH.
    raw = readmatrix(filepath, 'NumHeaderLines', 1);
    raw = raw(~any(isnan(raw), 2), :);

    t_ws = raw(:, 1);
    SM   = raw(:, 2);
    SWE  = raw(:, 3);
    SWS  = raw(:, 4);
end

function [TWS_ref, GWS] = computeGroundwaterStorage(t_grace, TWS_grace, t_ws, SM, SWE, SWS)
% computeGroundwaterStorage Implements A3 Steps 6A through 6C:
%   6A. Interpolates GRACE/GRACE-FO TWS onto the 192 water storage epochs.
%   6B. Removes the 2006-2021 mean from the interpolated GRACE TWS series.
%   6C. Computes GWS = TWS - (SM + SWE + SWS).

    % 6-A: Interpolate GRACE TWS onto the 192 water storage epochs (2006-2021)
    TWS_interp = interp1(t_grace, TWS_grace, t_ws, 'linear');

    % 6-B: Reference interpolated GRACE TWS to its 2006-2021 mean
    TWS_ref = TWS_interp - mean(TWS_interp);

    % 6-C: Subtract soil moisture, snow water equivalent, and surface water
    GWS = TWS_ref - (SM + SWE + SWS);
end
