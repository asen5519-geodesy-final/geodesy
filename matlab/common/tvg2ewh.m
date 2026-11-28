function [C_ewh, S_ewh] = tvg2ewh(nm, C_tvg, S_tvg, n_love, k_love, R, rho_ave, rho_w, opts)
% tvg2ewh Converts dimensionless TVG SH coefficients to Equivalent Water Height (EWH).
%
% Inputs:
%   nm         : [M x 2] matrix of [n, m] degree and order pairs
%   C_tvg      : [M x T] matrix (or [M x 1] vector) of delta C_nm
%   S_tvg      : [M x T] matrix (or [M x 1] vector) of delta S_nm
%   n_love     : Vector of degrees from PREM-LLNs-complete.dat (starts at n = 1)
%   k_love     : Vector of potential load Love numbers k_n
%   R          : Radius of Earth [m]
%   rho_ave    : Average density of Earth [kg/m^3]
%   rho_w      : Density of water [kg/m^3]
%   opts.Units : "m" (default, for A2/A3) or "cm" (for A1 cm/yr maps)

arguments
    nm (:,2) double
    C_tvg double
    S_tvg double
    n_love (:,1) double
    k_love (:,1) double
    R (1,1) double
    rho_ave (1,1) double
    rho_w (1,1) double
    opts.Units (1,1) string {mustBeMember(opts.Units, ["m", "cm"])} = "m"
end

n = nm(:, 1);

% Safely map k_n by degree (leaves k_0 = 0 if n = 0 is present)
k_n = zeros(size(n));
[found, loc] = ismember(n, n_love);
k_n(found) = k_love(loc(found));

% Scale factor [m EWH]
W_ewh_n = (R * rho_ave / (3 * rho_w)) .* (2*n + 1) ./ (1 + k_n);

if opts.Units == "cm"
    W_ewh_n = W_ewh_n * 100;
end

% Broadcast across all epochs T
C_ewh = W_ewh_n .* C_tvg;
S_ewh = W_ewh_n .* S_tvg;
end
