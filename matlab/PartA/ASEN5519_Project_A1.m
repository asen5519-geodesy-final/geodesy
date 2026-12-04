%% ASEN5519 Project Part A1 Sander Cochran 11/28/2026
clc; clear; close all;

%% Paths and constants
scriptDir = fileparts(mfilename('fullpath'));
repoDir   = fullfile(scriptDir, '..', '..');
dataDir   = fullfile(repoDir, 'data');
addpath(fullfile(repoDir, 'matlab', 'common'));
addpath(genpath(fullfile(repoDir, 'matlab', 'shbundle-library')), '-end');

const = getPartAConstants;

%% A1. Earth's water cycle
%% 1. and 2. Load monthly spherical harmonics, compute TVG
graceDir = fullfile(dataDir, 'GRACE_GRACE-FO_L2');
[nm, delta_C, delta_S, t] = loadGraceL2(graceDir, RefMode="mean", CacheFile=fullfile(dataDir, 'grace_l2_raw.mat'));
% Compute delta_t referenced to t1
delta_t = t - t(1);

%% 3.Fit linear trend and sinusoid to TVG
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

%% 5. GIA
% Plot map of geoid height rate due to GIA
ncFile = fullfile(dataDir, 'Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc');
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
% Zero out degrees 0 and 1 (conservation of mass & CM reference frame)
GIA_CS(1:2, 1:2) = 0;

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
PREM_LLN = importdata(fullfile(dataDir, 'PREM-LLNs-complete.dat'));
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
