function F = synthesizeAtPoints(nm, C, S, latDeg, lonDeg, w_n)
% synthesizeAtPoints Evaluates a degree-weighted SH series at scattered points.
%
%   F(p, t) = sum_n w_n sum_m Pbar_nm(cos theta_p) [C_nm(t) cos(m lam_p) + S_nm(t) sin(m lam_p)]
%
% Inputs:
%   nm     : [M x 2] matrix of [n, m] pairs (rows of C and S)
%   C, S   : [M x T] SH coefficients (one column per epoch)
%   latDeg : [P x 1] latitudes of the points [deg]
%   lonDeg : [P x 1] longitudes of the points [deg]
%   w_n    : [(N_max+1) x 1] degree weights, w_n(n+1) multiplies degree n
%            (e.g. R*h'_n/(1+k'_n) for vertical deformation)
%
% Output:
%   F      : [P x T] synthesized values at each point and epoch

arguments
    nm (:,2) double
    C double
    S double
    latDeg (:,1) double
    lonDeg (:,1) double
    w_n (:,1) double
end

theta = deg2rad(90 - latDeg);       % co-latitude [rad]
lam   = deg2rad(lonDeg);
nP    = numel(theta);
M     = size(nm, 1);

% Design matrices: F = A_C * C + A_S * S
A_C = zeros(nP, M);
A_S = zeros(nP, M);
for m = unique(nm(:, 2))'
    rows = find(nm(:, 2) == m);
    n    = nm(rows, 1)';
    P    = plm(n, m, theta);                    % [nP x numel(n)], fully normalized
    Pw   = P .* w_n(n + 1)';                    % apply degree weights
    A_C(:, rows) = Pw .* cos(m * lam);
    A_S(:, rows) = Pw .* sin(m * lam);
end

F = A_C * C + A_S * S;
end
