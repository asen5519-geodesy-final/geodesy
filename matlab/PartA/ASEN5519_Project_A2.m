%% ASEN5519 Project Part A2 - Greenland Ice Sheet Mass Loss
% Sarajane Crawford
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));
addpath(genpath(fullfile(repoDir, 'matlab', 'shbundle-library')), '-end');

const = getPartAConstants;

%% 1. and 2. Load monthly SH coefficients, TVG referenced to first month (Apr 2002)
[nm, delta_C, delta_S, t] = loadGraceL2(fullfile(dataDir, 'GRACE_GRACE-FO_L2'), ...
    RefMode="first", CacheFile=fullfile(dataDir, 'grace_l2_raw.mat'));
fprintf('Loaded %d monthly solutions, %.3f to %.3f\n', numel(t), t(1), t(end));

%% 3. GIA correction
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

% GIA time series referenced to t(1), removed from GRACE TVG
[C_corr, S_corr] = applyGIACorrection(delta_C, delta_S, C_gia_rate, S_gia_rate, t, "first");

%% Convert GIA-corrected TVG to EWH coefficients [m]
PREM_LLN = importdata(fullfile(dataDir, 'PREM-LLNs-complete.dat'));
n_love = PREM_LLN.data(:, 1);
k_love = PREM_LLN.data(:, 4);

[C_ewh, S_ewh] = tvg2ewh(nm, C_corr, S_corr, n_love, k_love, ...
    const.R, const.rho_ave, const.rho_w, Units="m");

%% 4. Greenland basin kernel and basin-averaged mass change time series
[K_orig, K_smooth, K_CS, borderLatLon] = createBasinKernel( ...
    fullfile(dataDir, 'Greenland_Border_Lat_long.txt'), ...
    const.lamRAD, const.phiRAD, const.R, const.N_max);

grnLat = [58, 85];
grnLon = [-75, -10];
plotSpatialMap(const.lamRAD, const.phiRAD, K_orig, ...
    'A2.4 Greenland Basin Kernel (Original)', ...
    LatLim=grnLat, LonLim=grnLon, BorderLatLon=borderLatLon, CLim=[0, 1]);
plotSpatialMap(const.lamRAD, const.phiRAD, K_smooth, ...
    'A2.4 Greenland Basin Kernel (SH Expansion to n = 60)', ...
    LatLim=grnLat, LonLim=grnLon, BorderLatLon=borderLatLon, CLim=[-0.2, 1.2]);

% Gaussian smoothing (150/300/450 km) + basin-averaging kernel (no smoothing)
radii_km = [150, 300, 450];
labels   = [compose("Gaussian %d km", radii_km), "Basin kernel"];
nCase    = numel(labels);
M_km3    = zeros(numel(t), nCase);   % mass change [km^3 EWH]

for k = 1:numel(radii_km)
    W_n = gaussianWeights(const.N_max, radii_km(k) * 1e3, const.R);
    [M_km3(:, k), basinArea_km2] = computeBasinAverage(nm, C_ewh, S_ewh, K_CS, ...
        const.R, Units="km3", W_n=W_n);
end
M_km3(:, end) = computeBasinAverage(nm, C_ewh, S_ewh, K_CS, const.R, Units="km3");
fprintf('Greenland area from kernel K_00: %.0f km^2\n', basinArea_km2);

colors = lines(nCase);
figure('Color', 'w');
hold on;
for k = 1:nCase
    plot(t, M_km3(:, k), '.-', 'Color', colors(k, :), 'LineWidth', 1.2, ...
        'MarkerSize', 8, 'DisplayName', labels(k));
end
grid on; box on;
xlabel('Year');
ylabel('Mass change [km^3 EWH]');
title('A2.4 Greenland Ice Sheet Mass Change (GIA-corrected, ref. Apr 2002)');
legend('Location', 'southwest');

%% 5. Total mass loss and linear trend
dt = t - t(1);
A  = [ones(size(dt)), dt];
X  = A \ M_km3;            % row 1 = intercept, row 2 = rate [km^3/yr]
rate_km3yr = X(2, :);

fprintf('\nA2.5 Greenland Ice Sheet mass change since %.3f\n', t(1));
fprintf('%-16s %16s %20s %18s\n', 'Method', 'Last month [km3]', 'Trend x span [km3]', 'Rate [km3/yr]');
for k = 1:nCase
    fprintf('%-16s %16.0f %20.0f %18.1f\n', labels(k), M_km3(end, k), ...
        rate_km3yr(k) * dt(end), rate_km3yr(k));
end

figure('Color', 'w');
hold on;
for k = 1:nCase
    plot(t, M_km3(:, k), '.', 'Color', colors(k, :), 'MarkerSize', 8, ...
        'DisplayName', labels(k));
    plot(t, A * X(:, k), '-', 'Color', colors(k, :), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Trend: %.0f km^3/yr', rate_km3yr(k)));
end
grid on; box on;
xlabel('Year');
ylabel('Mass change [km^3 EWH]');
title('A2.5 Greenland Mass Change with Linear Trends');
legend('Location', 'southwest', 'NumColumns', 2);

%% 6. Global mean sea level contribution
% Melt mass spread uniformly over the ocean: dh = -dM / A_ocean
% km^3 / km^2 = km -> x 1e6 mm/km
GMSL_mm = -M_km3 / const.A_ocean_km2 * 1e6;
GMSL_rate_mmyr = -rate_km3yr / const.A_ocean_km2 * 1e6;

fprintf('\nA2.6 Greenland contribution to GMSL since %.3f\n', t(1));
fprintf('%-16s %16s %20s %16s\n', 'Method', 'Last month [mm]', 'Trend x span [mm]', 'Rate [mm/yr]');
for k = 1:nCase
    fprintf('%-16s %16.2f %20.2f %16.3f\n', labels(k), GMSL_mm(end, k), ...
        GMSL_rate_mmyr(k) * dt(end), GMSL_rate_mmyr(k));
end

figure('Color', 'w');
hold on;
for k = 1:nCase
    plot(t, GMSL_mm(:, k), '.-', 'Color', colors(k, :), 'LineWidth', 1.2, ...
        'MarkerSize', 8, 'DisplayName', labels(k));
end
grid on; box on;
xlabel('Year');
ylabel('Global mean sea level change [mm]');
title('A2.6 GMSL Rise from Greenland Ice Mass Loss (ref. Apr 2002)');
legend('Location', 'northwest');
