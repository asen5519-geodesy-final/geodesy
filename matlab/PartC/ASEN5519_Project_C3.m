%% ASEN5519 Project Part C3 Sander Cochran 12/06/2026
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));
addpath(genpath(fullfile(repoDir, 'matlab', 'shbundle-library')), '-end');

const = getPartCConstants;

%% C3. Predict polar motion from GRACE
% Load coefficients
grace_c21_s21 = readtable(fullfile(dataDir, 'GRACE_C21_S21.txt'), ...
    'Delimiter', {'\t', ' '}, ...
    'MultipleDelimsAsOne', true);

% Load observed EOP
obs_eop = readtable(fullfile(dataDir, 'EoP_IERS_filtered.txt'), ...
    'Delimiter', {'\t', ' '}, ...
    'MultipleDelimsAsOne', true);

dt_eop = datetime(obs_eop.Year, obs_eop.Month, obs_eop.Day);
% Convert to decimal year
decyr_eop = dt2decimal(dt_eop);

% Compute predicted polar motion
K = 1000 * 180 / pi * 3600;
transfer_function = K * -1.6 * sqrt(5/3) * const.M * const.R^2 /...
    (const.C - const.A);

x_p = transfer_function * grace_c21_s21.C21_normalized;
y_p = transfer_function * grace_c21_s21.S21_normalized;

%% Compute monthly-averaged observed EOP at GRACE epochs
t_grace   = grace_c21_s21.DecimalYear;
half_win  = 15 / 365.25; % +/- 15 days in decimal years
obs_xp_mo = nan(size(t_grace));
obs_yp_mo = nan(size(t_grace));

for i = 1:numel(t_grace)
    idx = abs(decyr_eop - t_grace(i)) <= half_win;
    obs_xp_mo(i) = mean(obs_eop.Xp_mas(idx), 'omitnan');
    obs_yp_mo(i) = mean(obs_eop.Yp_mas(idx), 'omitnan');
end

% Valid overlapping epochs
vx = ~isnan(obs_xp_mo) & ~isnan(x_p);
vy = ~isnan(obs_yp_mo) & ~isnan(y_p);

% Linear trends [mas/yr] (shift t to avoid polyfit conditioning warning)
dt_x = t_grace(vx) - t_grace(1);
dt_y = t_grace(vy) - t_grace(1);

p_obs_x  = polyfit(dt_x, obs_xp_mo(vx), 1);
p_pred_x = polyfit(dt_x, x_p(vx),       1);
p_obs_y  = polyfit(dt_y, obs_yp_mo(vy), 1);
p_pred_y = polyfit(dt_y, y_p(vy),       1);

% Agreement metrics (monthly observed vs. GRACE predicted)
r_x    = corr(obs_xp_mo, x_p, 'Rows', 'complete');
rmse_x = sqrt(mean((obs_xp_mo - x_p).^2, 'omitnan'));
r_y    = corr(obs_yp_mo, y_p, 'Rows', 'complete');
rmse_y = sqrt(mean((obs_yp_mo - y_p).^2, 'omitnan'));

% Detrended correlation using linear fits
r_x_detrend = corr(obs_xp_mo(vx) - polyval(p_obs_x, dt_x), ...
                   x_p(vx)       - polyval(p_pred_x, dt_x));
r_y_detrend = corr(obs_yp_mo(vy) - polyval(p_obs_y, dt_y), ...
                   y_p(vy)       - polyval(p_pred_y, dt_y));

fprintf('x_p: r = %.3f, RMSE = %.2f mas, r_detrend = %.3f | trend: Obs = %+.2f, Pred = %+.2f mas/yr\n', ...
    r_x, rmse_x, r_x_detrend, p_obs_x(1), p_pred_x(1));
fprintf('y_p: r = %.3f, RMSE = %.2f mas, r_detrend = %.3f | trend: Obs = %+.2f, Pred = %+.2f mas/yr\n', ...
    r_y, rmse_y, r_y_detrend, p_obs_y(1), p_pred_y(1));

%% Insert NaNs at GRACE/GRACE-FO gaps (> 3 months)
t_plot      = t_grace;
obs_xp_plot = obs_xp_mo;
obs_yp_plot = obs_yp_mo;
xp_plot     = x_p;
yp_plot     = y_p;

gap_idx = find(diff(t_plot) > 0.25);
for k = numel(gap_idx):-1:1
    idx = gap_idx(k);
    t_plot      = [t_plot(1:idx);      NaN; t_plot(idx+1:end)];
    obs_xp_plot = [obs_xp_plot(1:idx); NaN; obs_xp_plot(idx+1:end)];
    obs_yp_plot = [obs_yp_plot(1:idx); NaN; obs_yp_plot(idx+1:end)];
    xp_plot     = [xp_plot(1:idx);     NaN; xp_plot(idx+1:end)];
    yp_plot     = [yp_plot(1:idx);     NaN; yp_plot(idx+1:end)];
end

%% Plot of predicted vs observed polar motion
figure;
t = tiledlayout(2, 1, 'TileSpacing', 'compact');

% x_p
nexttile;
plot(decyr_eop, obs_eop.Xp_mas, 'Color', [0.5 0.5 0.5 0.25], 'LineWidth', 0.5);
hold on;
plot(t_plot, obs_xp_plot, 'LineWidth', 1.25);
plot(t_plot, xp_plot,     'LineWidth', 1.5);
ylabel('x_p (mas)');
legend('Observed Daily', 'Observed Monthly Avg', 'Predicted (GRACE/GRACE-FO)', ...
    'Location', 'northwest');
xlim([2002, 2026]);
%xticklabels({});
grid on;

% y_p
nexttile;
plot(decyr_eop, obs_eop.Yp_mas, 'Color', [0.5 0.5 0.5 0.25], 'LineWidth', 0.5);
hold on;
plot(t_plot, obs_yp_plot, 'LineWidth', 1.25);
plot(t_plot, yp_plot,     'LineWidth', 1.5);
xlabel('Decimal Year');
ylabel('y_p (mas)');
legend('Observed Daily', 'Observed Monthly Avg', 'Predicted (GRACE/GRACE-FO)', ...
    'Location', 'southwest');
xlim([2002, 2026]);
grid on;

title(t, 'Observed vs. Predicted Polar Motion (GRACE/GRACE-FO)');

%% Helpers
% There is a function to do this in the aerospace toolbox, but trying to
% keep this portable.
function d = dt2decimal(dt)
% Convert datetime array to decimal year
    startOfYear = dateshift(dt, 'start', 'year');
    endOfYear   = dateshift(dt, 'start', 'year') + calyears(1);
    
    d = year(dt) + (dt - startOfYear) ./ (endOfYear - startOfYear);
end

%% EC2: A Poem
% The Earth
% Mass
% Rotating, changing, gravitating
% Coupled dynamical processes
% Gravity global
% On a mountain snow accumulating
% Stressing, straining, rebounding
% Above 