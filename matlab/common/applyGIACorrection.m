function [C_corr, S_corr] = applyGIACorrection(C_tvg, S_tvg, C_gia_rate, S_gia_rate, t, refMode)
% applyGIACorrection Removes linear GIA trend referenced to the matching epoch.
%
% Inputs:
%   C_tvg, S_tvg           : [M x T] GRACE/GRACE-FO TVG SH coefficients
%   C_gia_rate, S_gia_rate : [M x 1] GIA dimensionless potential SH trend [1/yr]
%   t                      : [T x 1] or [1 x T] observation epochs [decimal year]
%   refMode                : "mean" (A3) or "first" (A2)

arguments
    C_tvg double
    S_tvg double
    C_gia_rate (:,1) double
    S_gia_rate (:,1) double
    t (:,1) double
    refMode (1,1) string {mustBeMember(refMode, ["mean", "first"])}
end

switch refMode
    case "mean"
        t_ref = mean(t);
    case "first"
        t_ref = t(1);
end

% Row vector of elapsed years [1 x T]
dt = (t - t_ref)';

% Remove GIA time series from TVG
C_corr = C_tvg - C_gia_rate * dt;
S_corr = S_tvg - S_gia_rate * dt;
end
