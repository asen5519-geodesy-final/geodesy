%% ASEN5519 Project Part C1 - Time Series and PSD of Polar Motion
% Sarajane Crawford
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));

const = getPartCConstants;   % R, M, C, A
fs    = const.days_per_year; % daily samples -> sampling frequency [samples/yr]

%% Load polar motion (IERS EOP 20 C04, daily at 12h UTC, 1984-now)
eop  = loadEOPC04(fullfile(dataDir, 'eopc04_20.dPsi_dEps.12h.1984-now.txt'));
t    = eop.t;
xp   = eop.xp;               % [arcsec]
yp   = eop.yp;               % [arcsec]
fprintf('Polar motion: %d daily samples, %.3f to %.3f (%.1f yr), sampling steps [days]: %s\n', ...
    numel(t), t(1), t(end), t(end) - t(1), mat2str(unique(diff(eop.mjd))'));

%% Time series of x_p and y_p
figure('Color', 'w', 'Position', [100, 100, 1000, 600]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
plot(t, xp, 'b-', 'LineWidth', 0.8); grid on;
ylabel('x_p [arcsec]'); title('C1 Polar Motion x_p (IERS EOP 20 C04)');
nexttile;
plot(t, yp, 'r-', 'LineWidth', 0.8); grid on;
ylabel('y_p [arcsec]'); xlabel('Year'); title('C1 Polar Motion y_p (IERS EOP 20 C04)');

%% Power spectral density (pwelch, Signal Processing Toolbox)
% The linear trend (pole drift) is removed first so its power does not leak into the spectrum.
x_mas = detrend(xp * 1e3);            % [mas]
y_mas = detrend(yp * 1e3);
N     = numel(x_mas);

% (1) Full record, Hann window: finest frequency resolution (1 segment)
window   = hann(N);
noverlap = 0;
[Px, f] = pwelch(x_mas, window, noverlap, [], fs);   % [mas^2 / cpy]
[Py, ~] = pwelch(y_mas, window, noverlap, [], fs);

% (2) Welch's method: 20-yr Hann segments with 50% overlap (3 segments averaged).
% Segments must be much longer than the 6.4-yr annual-Chandler beat period to keep
% the two peaks separate; 10-yr segments merge them into one peak.
window_W   = hann(round(20 * fs));
noverlap_W = floor(length(window_W) / 2);
[PxW, fW] = pwelch(x_mas, window_W, noverlap_W, [], fs);
[PyW, ~]  = pwelch(y_mas, window_W, noverlap_W, [], fs);
fprintf('Frequency bin spacing: full record %.4f cpy, Welch (20-yr segments) %.4f cpy\n', ...
    f(2), fW(2));

% Locate the annual and Chandler peaks
inBand = @(lo, hi) (f >= lo & f <= hi);
[~, iAx] = max(Px .* inBand(0.95, 1.05));   [~, iAy] = max(Py .* inBand(0.95, 1.05));
[~, iCx] = max(Px .* inBand(0.75, 0.95));   [~, iCy] = max(Py .* inBand(0.75, 0.95));
fprintf('Annual peak:   x %.4f cpy (%.1f d), y %.4f cpy (%.1f d)\n', ...
    f(iAx), fs / f(iAx), f(iAy), fs / f(iAy));
fprintf('Chandler peak: x %.4f cpy (%.1f d), y %.4f cpy (%.1f d)\n', ...
    f(iCx), fs / f(iCx), f(iCy), fs / f(iCy));

% Refine the Chandler period by least squares: scan trial periods and keep the one that
% minimizes the residual of a trend + annual + Chandler fit to x_p and y_p together
T_try = (400:0.5:470)' / fs;   % [yr]
rssC  = zeros(size(T_try));
for j = 1:numel(T_try)
    [~, ~, rx] = fitSinusoids(t, xp * 1e3, [1; T_try(j)]);
    [~, ~, ry] = fitSinusoids(t, yp * 1e3, [1; T_try(j)]);
    rssC(j) = sum(rx.^2) + sum(ry.^2);
end
[~, jBest] = min(rssC);
T_CW = T_try(jBest);                       % Chandler period [yr]
f_CW = 1 / T_CW;                           % [cpy]
[ampX, cX] = fitSinusoids(t, xp * 1e3, [1; T_CW]);
[ampY, cY] = fitSinusoids(t, yp * 1e3, [1; T_CW]);
fprintf('Least squares Chandler period: %.1f days (%.3f cpy)\n', T_CW * fs, f_CW);
fprintf('Linear pole drift: x %.2f mas/yr, y %.2f mas/yr (%.2f mas/yr toward %.1f deg E)\n', ...
    cX(2), cY(2), hypot(cX(2), cY(2)), atan2d(-cY(2), cX(2)));
fprintf('Amplitudes [mas]:  annual x %.1f, y %.1f | Chandler x %.1f, y %.1f\n', ...
    ampX(1), ampY(1), ampX(2), ampY(2));
fprintf('Beat period of annual and Chandler wobbles: %.2f yr\n', 1 / (1 - f_CW));

% Euler (rigid Earth) free wobble period from Euler's equations):
%   sigma_E = Omega (C - A) / A  ->  T_E = A / (C - A) sidereal days
T_E_sid = const.A / (const.C - const.A);
T_E     = T_E_sid * const.sidereal_day_solar;
fprintf('Euler period: %.1f sidereal days = %.1f solar days (observed Chandler %.0f%% longer)\n', ...
    T_E_sid, T_E, 100 * (T_CW * fs / T_E - 1));

%% PSD plots with the annual and Chandler frequencies marked
figure('Color', 'w', 'Position', [100, 100, 1000, 650]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
comps = {Px, PxW, 'x_p', 'b'; Py, PyW, 'y_p', 'r'};
for c = 1:2
    nexttile;
    semilogy(f, comps{c, 1}, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1); hold on; grid on;
    semilogy(fW, comps{c, 2}, '-', 'Color', comps{c, 4}, 'LineWidth', 1.6);
    xline(f_CW, 'k--', sprintf('Chandler (%.0f d)', T_CW * fs), 'LineWidth', 1.2, ...
        'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'left');
    xline(1, 'k-.', 'Annual (365 d)', 'LineWidth', 1.2, ...
        'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'right');
    xlim([0, 3]); ylim([1e-2, 1e7]);
    ylabel(['PSD of ' comps{c, 3} ' [mas^2/cpy]']);
    title(['C1 Power Spectral Density of ' comps{c, 3}]);
    legend('Full record (Hann)', 'Welch (20-yr Hann segments, 50% overlap)', 'Location', 'northeast');
end
xlabel('Frequency [cycles per year]');

% Full frequency range on log-log axes
figure('Color', 'w', 'Position', [100, 100, 1000, 450]);
loglog(f(2:end), Px(2:end), 'b-', f(2:end), Py(2:end), 'r-', 'LineWidth', 1); hold on; grid on;
xline(f_CW, 'k--', 'Chandler', 'LineWidth', 1.2, 'LabelHorizontalAlignment', 'left');
xline(1, 'k-.', 'Annual', 'LineWidth', 1.2);
xlim([f(2), fs / 2]);
xlabel('Frequency [cycles per year]'); ylabel('PSD [mas^2/cpy]');
legend('x_p', 'y_p', 'Location', 'southwest');
title('C1 Power Spectral Density of Polar Motion (full frequency range)');
