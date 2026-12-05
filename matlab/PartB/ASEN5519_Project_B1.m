%% ASEN5519 Project Part B1 - GNSS Elastic Loading in the Amazon from GRACE/GRACE-FO
% Sarajane Crawford
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));
addpath(genpath(fullfile(repoDir, 'matlab', 'shbundle-library')), '-end');

const = getPartAConstants;   % R, rho_w, rho_ave, N_max, 0.5-deg grid (same values as Part B)

% GNSS stations [lat, lon] in degrees
sites = ["MTSR", "PICR", "MABA", "BELE", "BOAV", "AMCO", "MTCN", ...
         "MTJI", "SAGA", "NAUS", "PAIT", "APMA", "TOGU"];
latLon = [-12.545, -55.727;  -10.430, -45.173;  -5.362, -49.122;  -1.409, -48.463;
            2.845, -60.701;   -4.872, -65.334; -13.556, -52.271; -11.449, -58.724;
           -0.144, -67.058;   -3.023, -60.055;  -4.288, -56.036;   0.047, -51.097;
          -11.747, -49.049];
nSite = numel(sites);

%% 1. Read daily GNSS vertical deformation, remove temporal mean
gnss = struct('site', cell(nSite, 1));
for k = 1:nSite
    D = readmatrix(fullfile(dataDir, 'Amazon-GNSS', sites(k) + ".txt"), 'NumHeaderLines', 1);
    d = datetime(D(:, 1), D(:, 2), D(:, 3));
    gnss(k).site  = sites(k);
    gnss(k).date  = d;
    gnss(k).t     = decimalYear(d);
    gnss(k).h     = (D(:, 4) - mean(D(:, 4))) * 1e3;     % zero-mean [mm]
end

%% 2. Monthly means of the daily GNSS time series
for k = 1:nSite
    ym = year(gnss(k).date) * 12 + month(gnss(k).date) - 1;   % unique month index
    [g, ymU] = findgroups(ym);
    gnss(k).ym_mon = ymU;
    gnss(k).t_mon  = floor(ymU / 12) + (mod(ymU, 12) + 0.5) / 12;   % mid-month [yr]
    gnss(k).h_mon  = splitapply(@mean, gnss(k).h, g);
end

%% 3. Plot daily and monthly GNSS vertical deformation
fig = figure('Color', 'w', 'Position', [50 50 1400 1000]);
tl = tiledlayout(5, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nSite
    nexttile; hold on; box on; grid on;
    plot(gnss(k).t, gnss(k).h, '.', 'Color', [0.65 0.65 0.65], 'MarkerSize', 3);
    plot(gnss(k).t_mon, gnss(k).h_mon, 'b-', 'LineWidth', 1.2);
    title(sites(k)); xlim([2002 2027]);
end
lg = legend('Daily', 'Monthly mean', 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
xlabel(tl, 'Year'); ylabel(tl, 'Vertical deformation [mm]');
title(tl, 'B1.3 GNSS Vertical Deformation in the Amazon Basin (zero mean)');

% Summary statistics for the report !!
fprintf('\nB1.3 GNSS summary\n%-5s %8s %8s %9s %9s %10s %10s %11s\n', 'Site', 'Start', 'End', ...
    'Std[mm]', 'P2P[mm]', 'Amp[mm]', 'PeakUp', 'Resid[mm]');
monthNames = ["Jan" "Feb" "Mar" "Apr" "May" "Jun" "Jul" "Aug" "Sep" "Oct" "Nov" "Dec"];
for k = 1:nSite
    tm = gnss(k).t_mon;
    A  = [ones(size(tm)), tm - mean(tm), cos(2*pi*tm), sin(2*pi*tm)];
    x  = A \ gnss(k).h_mon;
    gnss(k).annAmp   = hypot(x(3), x(4));
    peakFrac         = mod(atan2(x(4), x(3)) / (2*pi), 1);        % fraction of year at max uplift
    gnss(k).peakMon  = monthNames(floor(peakFrac * 12) + 1);
    gnss(k).residRMS = rms(gnss(k).h_mon - A * x);                  % interannual + noise
    fprintf('%-5s %8.2f %8.2f %9.1f %9.1f %10.1f %10s %11.1f\n', sites(k), gnss(k).t(1), ...
        gnss(k).t(end), std(gnss(k).h_mon), max(gnss(k).h_mon) - min(gnss(k).h_mon), ...
        gnss(k).annAmp, gnss(k).peakMon, gnss(k).residRMS);
end

%% 4. Elastic vertical deformation from GRACE/GRACE-FO (degree 60, no filter)
[nm, delta_C, delta_S, t_grace] = loadGraceL2(fullfile(dataDir, 'GRACE_GRACE-FO_L2'), ...
    RefMode="mean", CacheFile=fullfile(dataDir, 'grace_l2_raw.mat'));

PREM_LLN = importdata(fullfile(dataDir, 'PREM-LLNs-complete.dat'));
[h_n, k_n] = loveNumbersByDegree(PREM_LLN.data, const.N_max);

% S_V = R sum_n h'_n/(1+k'_n) sum_m [dC cos + dS sin] Pbar_nm   (Eq. 1)
w_SV = const.R * h_n ./ (1 + k_n);                                     % [m]
SV_grace = synthesizeAtPoints(nm, delta_C, delta_S, latLon(:, 1), latLon(:, 2), w_SV) * 1e3;  % [mm]

ym_grace = gracemonthIndex(t_grace);

%% 5. Compare GRACE/GRACE-FO with GNSS over the common period
stats = table('Size', [nSite 7], ...
    'VariableTypes', ["string", "double", "double", "double", "double", "double", "double"], ...
    'VariableNames', ["Site", "nMonths", "Corr", "RMS_GNSS_mm", "RMS_GRACE_mm", ...
                      "RMS_diff_mm", "VarReduction_pct"]);

fig = figure('Color', 'w', 'Position', [50 50 1400 1000]);
tl = tiledlayout(5, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nSite
    % Months present in both data sets
    [ymC, iG, iN] = intersect(gnss(k).ym_mon, ym_grace);
    tStart = floor(ymC(1) / 12) + mod(ymC(1), 12) / 12;
    tEnd   = floor(ymC(end) / 12) + (mod(ymC(end), 12) + 1) / 12;

    % Remove each series' mean over the overlapping period
    gn_mon = gnss(k).h_mon(iG) - mean(gnss(k).h_mon(iG));
    gr_mon = SV_grace(k, iN)'   - mean(SV_grace(k, iN));
    inDay  = gnss(k).t >= tStart & gnss(k).t < tEnd;
    gn_day = gnss(k).h(inDay) - mean(gnss(k).h(inDay));
    t_mon  = gnss(k).t_mon(iG);

    % Agreement metrics on the common months
    r = corrcoef(gn_mon, gr_mon);
    stats(k, :) = {sites(k), numel(ymC), r(1, 2), rms(gn_mon), rms(gr_mon), rms(gn_mon - gr_mon), ...
        100 * (1 - var(gn_mon - gr_mon) / var(gn_mon))};

    nexttile; hold on; box on; grid on;
    plot(gnss(k).t(inDay), gn_day, '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 3);
    plot(t_mon, gn_mon, 'b-', 'LineWidth', 1.1);
    plot(t_mon, gr_mon, 'r-', 'LineWidth', 1.1);
    title(sprintf('%s  (r = %.2f)', sites(k), r(1, 2))); xlim([2002 2027]);
end
lg = legend('GNSS daily', 'GNSS monthly', 'GRACE/-FO', 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
xlabel(tl, 'Year'); ylabel(tl, 'Vertical deformation [mm]');
title(tl, 'B1.5 GNSS vs. GRACE/GRACE-FO Elastic Vertical Deformation (common-period mean removed)');

%% 6. Agreement between GRACE/GRACE-FO and GNSS
fprintf('\nB1.6 Agreement (monthly, common months)\n');
disp(sortrows(stats, 'Corr', 'descend'));

%% 7. One unfiltered month: surface mass change vs. elastic vertical deformation
t_map = 2020.29;                                   % month to map (April 2020, wet season)
[~, iMap] = min(abs(t_grace - t_map));
fprintf('\nB1.7 Mapping month: %.3f\n', t_grace(iMap));

[C_ewh, S_ewh] = tvg2ewh(nm, delta_C(:, iMap), delta_S(:, iMap), PREM_LLN.data(:, 1), ...
    PREM_LLN.data(:, 4), const.R, const.rho_ave, const.rho_w, Units="m");
lat_g  = rad2deg(const.phiRAD)';
lon_g  = rad2deg(const.lamRAD);

EWH_map = vec2cs(nm', C_ewh', S_ewh');
EWH_map = gshs_grid(EWH_map, const.lamRAD, const.phiRAD, const.R, 'height', 0, ...
    'max_lm', const.N_max, 'quant', 'none', 'sub_WGS84', false);                % [m]
SV_cs   = vec2cs(nm', (w_SV(nm(:, 1) + 1) .* delta_C(:, iMap))', ...
                      (w_SV(nm(:, 1) + 1) .* delta_S(:, iMap))');
SV_map  = gshs_grid(SV_cs, const.lamRAD, const.phiRAD, const.R, 'height', 0, ...
    'max_lm', const.N_max, 'quant', 'none', 'sub_WGS84', false) * 1e3;         % [mm]

amzLat = [-20, 8];
amzLon = [-80, -35];
cmap = blueWhiteRed(256);
plotSpatialMap(const.lamRAD, const.phiRAD, EWH_map, ...
    sprintf('B1.7 Surface Mass Change, %.2f (unfiltered, n \\leq 60)', t_grace(iMap)), ...
    LatLim=amzLat, LonLim=amzLon, CLim=[-0.6, 0.6], ColorbarLabel='m EWH', Colormap=cmap);
geoshow(latLon(:, 1), latLon(:, 2), 'DisplayType', 'point', 'Marker', '^', ...
    'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'y', 'MarkerSize', 7);
plotSpatialMap(const.lamRAD, const.phiRAD, SV_map, ...
    sprintf('B1.7 Elastic Vertical Deformation, %.2f (unfiltered, n \\leq 60)', t_grace(iMap)), ...
    LatLim=amzLat, LonLim=amzLon, CLim=[-25, 25], ColorbarLabel='mm', Colormap=cmap);
geoshow(latLon(:, 1), latLon(:, 2), 'DisplayType', 'point', 'Marker', '^', ...
    'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'y', 'MarkerSize', 7);

% Degree-dependent transfer functions: why noise affects the two quantities differently
n = (0:const.N_max)';
w_EWH = const.R * const.rho_ave / (3 * const.rho_w) * (2 * n + 1) ./ (1 + k_n);   % [m]
figure('Color', 'w');
semilogy(n(3:end), abs(w_EWH(3:end)) / abs(w_EWH(3)), 'b-', 'LineWidth', 1.5); hold on;
semilogy(n(3:end), abs(w_SV(3:end)) / abs(w_SV(3)), 'r-', 'LineWidth', 1.5);
grid on; xlabel('Degree n'); ylabel('Weight relative to degree 2');
legend('EWH: (2n+1)/(1+k''_n)', 'Vertical: |h''_n|/(1+k''_n)', 'Location', 'west');
title('B1.7 Degree Weights Applied to TVG Coefficients');

% Noise level: RMS of each map over the region relative to its RMS at low degrees
inBox = lat_g >= amzLat(1) & lat_g <= amzLat(2) & ...
    (lon_g - 360 >= amzLon(1) & lon_g - 360 <= amzLon(2));
fprintf('Map RMS over Amazon box: EWH %.3f m, vertical %.2f mm\n', ...
    rms(EWH_map(inBox)), rms(SV_map(inBox)));
fprintf('Weight at n = 60 relative to n = 2: EWH %.1f, vertical %.2f\n', ...
    w_EWH(end) / w_EWH(3), w_SV(end) / w_SV(3));
fprintf('h''_2 = %.4f, h''_60 = %.4f, k''_2 = %.4f, k''_60 = %.4f\n', ...
    h_n(3), h_n(end), k_n(3), k_n(end));

%% Local functions
function t = decimalYear(d)
% Decimal year at the middle of each day
y = year(d);
daysInYear = days(datetime(y + 1, 1, 1) - datetime(y, 1, 1));
t = y + (day(d, 'dayofyear') - 0.5) ./ daysInYear;
end

function ym = gracemonthIndex(t)
% Year*12 + (month-1) of each GRACE monthly solution from its decimal-year midpoint
y  = floor(t);
ym = y * 12 + floor((t - y) * 12);
end

function [h_n, k_n] = loveNumbersByDegree(LLN, N_max)
% PREM load Love numbers h'_n (col 2) and k'_n (col 4) indexed so that x(n+1) is degree n
h_n = zeros(N_max + 1, 1);
k_n = zeros(N_max + 1, 1);
keep = LLN(:, 1) <= N_max;
h_n(LLN(keep, 1) + 1) = LLN(keep, 2);
k_n(LLN(keep, 1) + 1) = LLN(keep, 4);
end

function cm = blueWhiteRed(n)
% Diverging colormap (from HW8)
h  = floor(n / 2);
up = linspace(0, 1, h)';
cm = [[up up ones(h, 1)]; [ones(n - h, 1) flipud(linspace(0, 1, n - h)') flipud(linspace(0, 1, n - h)')]];
end
