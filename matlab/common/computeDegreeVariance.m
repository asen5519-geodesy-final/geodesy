function [degrees, sigma_n_2] = computeDegreeVariance(nm, C_vec, S_vec)
% computeDegreeVariance Computes full SH degree variance across all orders m = 0:n.
% Sourced from HW5.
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
