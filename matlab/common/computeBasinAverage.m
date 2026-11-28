function [ts_ewh, basinArea_km2] = computeBasinAverage(nm, C_ewh, S_ewh, K_CS, R, opts)
% computeBasinAverage Computes basin-averaged EWH time series in the SH domain.
%
% Inputs:
%   nm         : [M x 2] matrix of [n, m] pairs corresponding to rows of C_ewh, S_ewh
%   C_ewh      : [M x T] EWH SH coefficients [m]
%   S_ewh      : [M x T] EWH SH coefficients [m]
%   K_CS       : SHBundle CS-format basin kernel from createBasinKernel()
%   R          : Radius of Earth [m]
%   opts.Units : "m" (default, A3) or "km3" (A2)
%   opts.W_n   : Optional [(N_max+1) x 1] degree weights (e.g., Gaussian filter)

arguments
    nm (:,2) double
    C_ewh double
    S_ewh double
    K_CS double
    R (1,1) double
    opts.Units (1,1) string {mustBeMember(opts.Units, ["m", "km3"])} = "m"
    opts.W_n double = []
end

% Convert kernel CS matrix to [n, m] vector format
[K_C_raw, K_S_raw, nm_K_raw] = cs2vec(K_CS, false);
nm_K = nm_K_raw'; % [M_k x 2]

% Extract degree-0 term K_00 = A_basin / (4 * pi * R^2)
idx00 = (nm_K(:,1) == 0 & nm_K(:,2) == 0);
K_00  = K_C_raw(idx00);
basinArea_m2  = 4 * pi * R^2 * K_00;
basinArea_km2 = basinArea_m2 / 1e6;

% Align kernel coefficients to the [n, m] ordering of GRACE/GRACE-FO
[found, loc] = ismember(nm, nm_K, 'rows');
K_C = zeros(size(nm, 1), 1);
K_S = zeros(size(nm, 1), 1);
K_C(found) = K_C_raw(loc(found))';
K_S(found) = K_S_raw(loc(found))';

% Apply optional degree-dependent filter weights (e.g., Gaussian smoothing)
if ~isempty(opts.W_n)
    w = opts.W_n(nm(:,1) + 1);
    C_use = w .* C_ewh;
    S_use = w .* S_ewh;
else
    C_use = C_ewh;
    S_use = S_ewh;
end

% Parseval inner product on the unit sphere (fully normalized SH)
% Equivalent to integral evaluation
inner_prod = (K_C' * C_use + K_S' * S_use)'; % [T x 1]

if opts.Units == "m"
    ts_ewh = inner_prod / K_00;
else % "km3"
    ts_ewh = inner_prod * (4 * pi * R^2) / 1e9;
end
end
