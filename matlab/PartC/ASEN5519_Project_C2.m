%% ASEN5519 Project Part C2 - Time Series and PSD of Length of Day (LOD)
% Sarajane Crawford
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));

const = getPartCConstants;
fs    = const.days_per_year;   % daily samples -> sampling frequency [samples/yr]

%% Load LOD (IERS EOP 20 C04, daily at 12h UTC, 1984-now)
eop = loadEOPC04(fullfile(dataDir, 'eopc04_20.dPsi_dEps.12h.1984-now.txt'));
t   = eop.t;
LOD = eop.LOD * 1e3;           % excess length of day [ms]
fprintf('LOD: %d daily samples, %.3f to %.3f; mean %.3f ms, range %.3f to %.3f ms\n', ...
    numel(t), t(1), t(end), mean(LOD), min(LOD), max(LOD));

% Corresponding change in rotation rate, dLOD/LOD = -d(omega)/omega
fprintf('Peak-to-peak LOD %.2f ms -> relative rotation-rate change %.1e\n', ...
    max(LOD) - min(LOD), (max(LOD) - min(LOD)) * 1e-3 / 86400);

%% Time series
figure('Color', 'w', 'Position', [100, 100, 1000, 650]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
plot(t, LOD, 'b-', 'LineWidth', 0.6); hold on; grid on;
% one-year running mean to show the interannual-to-decadal variations
plot(t, movmean(LOD, round(fs)), 'k-', 'LineWidth', 1.8);
ylabel('\DeltaLOD [ms]'); xlabel('Year');
legend('Daily', '1-yr running mean', 'Location', 'northeast');
title('C2 Excess Length of Day (IERS EOP 20 C04)');

nexttile;                      % one year, to show the fortnightly and monthly tides
yr = t >= 2020 & t < 2021;
plot(t(yr), LOD(yr), 'b.-', 'LineWidth', 0.8, 'MarkerSize', 6); grid on;
ylabel('\DeltaLOD [ms]'); xlabel('Year');
title('C2 Excess Length of Day, 2020 (fortnightly and monthly tidal oscillations)');

%% Power spectral density (pwelch, Signal Processing Toolbox)
% The linear trend is removed first so its power does not leak into the spectrum.
LOD_dt = detrend(LOD);
N      = numel(LOD_dt);

% (1) Full record, Hann window: resolves the decadal periods (1 segment)
window   = hann(N);
noverlap = 0;
[P, f] = pwelch(LOD_dt, window, noverlap, [], fs);   % [ms^2 / cpy]

% (2) Welch's method as in the class example: 5-yr Blackman-Harris segments with
% 50% overlap (16 segments averaged). The LOD peaks are far apart in frequency, so short
% segments still separate them while averaging reduces the noise in the spectrum.
window_W   = blackmanharris(round(5 * fs));
noverlap_W = floor(length(window_W) / 2);
[PW, fW] = pwelch(LOD_dt, window_W, noverlap_W, [], fs);
fprintf('Frequency bin spacing: full record %.4f cpy, Welch (5-yr segments) %.4f cpy\n', ...
    f(2), fW(2));

% Find the strongest spectral peaks above 0.3 cpy (periods shorter than ~3 yr)
isPk = [false; P(2:end-1) > P(1:end-2) & P(2:end-1) > P(3:end); false] & f > 0.3;
iPk  = find(isPk);
[~, o] = sort(P(iPk), 'descend');
iPk = iPk(o(1:8));
fprintf('Strongest LOD peaks (periods < 3 yr):\n');
for j = iPk'
    fprintf('  %8.2f days  (%7.3f cpy)  PSD %.3g ms^2/cpy\n', fs / f(j), f(j), P(j));
end

% Tidal and seasonal amplitudes by least squares (with trend):
% Sa (annual), Ssa (semiannual), Mm (monthly), Msm (31.8 d), Mf (fortnightly), Mtm (9.13 d)
names   = ["Annual (Sa)", "Semiannual (Ssa)", "Monthly (Mm)", "Msm", "Fortnightly (Mf)", "Mtm"];
periods = [365.25; 182.62; 27.555; 31.812; 13.661; 9.133] / fs;   % [yr]
[amp, coef] = fitSinusoids(t, LOD, periods);
fprintf('Least squares amplitudes [ms] (trend %.3f ms/yr over the record):\n', coef(2));
for j = 1:numel(periods)
    fprintf('  %-17s %7.2f d  %.3f ms\n', names(j), periods(j) * fs, amp(j));
end

%% PSD plot with the dominant frequencies marked
figure('Color', 'w', 'Position', [100, 100, 1000, 550]);
hFull  = loglog(f(2:end), P(2:end), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1); hold on; grid on;
hWelch = loglog(fW(2:end), PW(2:end), 'b-', 'LineWidth', 1.6);
marks = {1/20, '20 yr'; 1/8, '8 yr'; 0.5, '2 yr'; 1, 'Annual'; 2, 'Semiannual'; ...
         fs/27.555, 'Monthly (27.6 d)'; fs/13.661, 'Fortnightly (13.7 d)'; fs/9.133, '9.1 d'};
for j = 1:size(marks, 1)
    xline(marks{j, 1}, 'k--', marks{j, 2}, 'LineWidth', 1, ...
        'LabelVerticalAlignment', 'bottom', 'FontSize', 9);
end
xlim([f(2), fs / 2]);
legend([hFull, hWelch], 'Full record (Hann)', ...
    'Welch (5-yr Blackman-Harris segments, 50% overlap)', 'Location', 'northeast');
xlabel('Frequency [cycles per year]'); ylabel('PSD of \DeltaLOD [ms^2/cpy]');
title('C2 Power Spectral Density of Length of Day');
