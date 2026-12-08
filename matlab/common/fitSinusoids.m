function [amp, coef, resid] = fitSinusoids(t, y, periods)
% fitSinusoids Least squares fit of a bias, linear trend and sinusoids of known periods:
%   y(t) = a0 + a1 (t - mean(t)) + sum_j [c_j cos(2 pi t / T_j) + s_j sin(2 pi t / T_j)]
%
% Inputs:
%   t       : [N x 1] epochs (e.g. decimal years)
%   y       : [N x 1] observations
%   periods : [J x 1] periods T_j in the same units as t
%
% Outputs:
%   amp   : [J x 1] amplitude of each sinusoid, sqrt(c_j^2 + s_j^2)
%   coef  : [2 + 2J x 1] estimated [a0; a1; c_1; s_1; ...; c_J; s_J]
%   resid : [N x 1] fit residuals

arguments
    t (:,1) double
    y (:,1) double
    periods (:,1) double
end

w = 2 * pi ./ periods';
G = [ones(size(t)), t - mean(t), zeros(numel(t), 2 * numel(periods))];
G(:, 3:2:end) = cos(t * w);
G(:, 4:2:end) = sin(t * w);

coef  = G \ y;
resid = y - G * coef;
amp   = hypot(coef(3:2:end), coef(4:2:end));
end
