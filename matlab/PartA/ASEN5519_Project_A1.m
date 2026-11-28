%% ASEN5519 Project Part A1 Sander Cochran 11/28/2026
% Load part A constants
const = getPartAConstants;
%% A1. Earth's water cycle
%% 1. and 2. Load monthly spherical harmonics, compute TVG
graceDir = "GRACE_GRACE-FO_L2";
[nm, delta_C, delta_S, t] = loadGraceL2(graceDir, RefMode="mean", CacheFile="grace_l2_raw.mat");
% Compute delta_t referenced to t1
delta_t = t - t(1);
%% 3.Fit linear trend and sinusoid to TVG
%helper to do LS estimation
function A = createTrendAnnualMatrix(delta_t, T_ann)
% createTrendAnnualMatrix Creates the [T x 4] LS design matrix for a
% linear trend plus annual sinusoid:
%   y(t) = x0 + x_tr * delta_t + x_c * cos(2*pi/T_ann * delta_t) ...
%                              + x_s * sin(2*pi/T_ann * delta_t)
%
% Inputs:
%   delta_t : [T x 1] observation epochs relative to reference epoch [years]
%             (e.g., delta_t = t - t(1))
%   T_ann   : (Optional) annual period in same units as delta_t (default: 1 yr)
%
% Output:
%   A       : [T x 4] design matrix with columns [1, delta_t, cos, sin]

arguments
    delta_t (:,1) double
    T_ann (1,1) double = 1
end

omega = 2 * pi / T_ann;

A = [ones(size(delta_t)), ...
    delta_t, ...
    cos(omega * delta_t), ...
    sin(omega * delta_t)];
end

% Compute LS design matrix
A = createTrendAnnualMatrix(delta_t, 1);

% Solve for linear trend and sinusoid
X_C = A \ delta_C';
X_S = A \ delta_S';

%% 4. Compute and plot the degree variance of SH Coeff of TVG linear trend
% Extract 
delta_C_tr = X_C(2,:)';
delta_S_tr = X_S(2,:)';

% Compute and plot degree variance
[degrees, sigma_n_2] = computeDegreeVariance(nm, delta_C_tr, delta_S_tr);
plotDegreeVariance(degrees, sigma_n_2, "A1.4. Degree Variance of GRACE TVG Linear Trends");

% Helpers to compute and plot degree variance, sources from HW5
function [degrees, sigma_n_2] = computeDegreeVariance(nm, C_vec, S_vec)
% computeDegreeVariance Computes full SH degree variance across all orders m = 0:n.
%
% Inputs:
%   nm    : [M x 2] matrix of [n, m] degree and order pairs
%   C_vec : [M x 1] vector of C_nm coefficients
%   S_vec : [M x 1] vector of S_nm coefficients
%
% Outputs:
%   degrees   : [(N_max+1) x 1] column vector of degrees 0:N_max
%   sigma_n_2 : [(N_max+1) x 1] column vector of degree variances

C_vec = C_vec(:);
S_vec = S_vec(:);

N_max = max(nm(:, 1));
degrees = (0:N_max)';
sigma_n_2 = zeros(N_max + 1, 1);

for n = 0:N_max
    idx = (nm(:, 1) == n);
    sigma_n_2(n + 1) = sum(C_vec(idx).^2 + S_vec(idx).^2);
end
end

function fig = plotDegreeVariance(degrees, sigma_n_2, title_str)
% plotDegreeVariance Plots SH degree variance on a log y-axis.

arguments
    degrees (:,1) double
    sigma_n_2 (:,1) double
    title_str (1,1) string = "Degree Variance of TVG Linear Trends"
end

fig = figure('Color', 'w');
semilogy(degrees, sigma_n_2, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4, ...
    'DisplayName', '\sigma_n^2 (TVG Linear Trend)');

grid on;
xlim([2, max(degrees)]); % Degrees 0 and 1 are zero in GRACE L2
xlabel('Spherical Harmonic Degree (n)', 'FontSize', 12);
ylabel('Degree Variance [1/yr^2]', 'FontSize', 12);
title(title_str, 'FontSize', 13);
legend('Location', 'best', 'FontSize', 11);
end

%% 5. GIA
% Plot map of geoid height rate due to GIA
ncFile = 'Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc';
gia_raw = ncread(ncFile, 'GIA_geoid_rate_0km_smooth'); % Note this is 360 by 180 instead of 180 by 360
gia_lat = ncread(ncFile, 'lat'); % Note this is -89.5 to +89.5 deg
gia_lon = ncread(ncFile, 'lon');

% Reformat the data to match SHBundle expected format, latitude by long and
% decreasing latitude
gia_lat = deg2rad(flip(gia_lat));
gia_lon = deg2rad(gia_lon);
gia_grid = flipud(gia_raw');

% Plot GIA geoid height rate on a latitude-longitude grid
plotSpatialMap(gia_lon, gia_lat, gia_grid, ...
    'GIA Geoid Height Rate (m/yr)');

% Apply gsha to GIA
GIA_N_CS = gsha(gia_grid, 'aq', 'cell', const.N_max); % m/yr
% Divide by R to get to 1/yr
GIA_CS = GIA_N_CS / const.R; % 1 / yr

% Remove GIA TVG from the GRACE TVG trend
GRACE_tr_CS = vec2cs(nm', delta_C_tr', delta_S_tr');
TVG_tr_corr_CS = GRACE_tr_CS - GIA_CS;

% Convert to vector
[C_tr_corr, S_tr_corr, nm_corr] = cs2vec(TVG_tr_corr_CS, false);
% Transpose to keep everything as columns
C_tr_corr = C_tr_corr';
S_tr_corr = S_tr_corr';
nm_corr = nm_corr';

%% 6. Compute and plot GIA corrected TVG trend
PREM_LLN = importdata('PREM-LLNs-complete.dat');
n_love = PREM_LLN.data(:,1);
k_love = PREM_LLN.data(:,4);

[C_ewh_tr, S_ewh_tr] = tvg2ewh(nm_corr, C_tr_corr, S_tr_corr,...
    n_love, k_love, const.R, const.rho_ave, const.rho_w, Units="cm");

% Construct EWH trend grid
EWH_tr_CS = vec2cs(nm_corr', C_ewh_tr', S_ewh_tr');
EWH_rate = gshs_grid(EWH_tr_CS, const.lamRAD, const.phiRAD, const.R,...
    'height', 0, 'max_lm', const.N_max, 'quant', 'none', 'sub_WGS84', false);

% Plot the corrected trend
plotSpatialMap(const.lamRAD, const.phiRAD, EWH_rate, ...
    'GIA-Corrected Surface Mass Change Rate (2002-2025)', ...
    CLim=[-2,2], ColorbarLabel='cm EWH/yr');
