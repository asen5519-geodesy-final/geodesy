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
