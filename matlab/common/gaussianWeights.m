function W = gaussianWeights(N_max, r, R)
% gaussianWeights Degree-dependent Gaussian smoothing weights W_n (Jekeli/Wahr).
%
% Inputs:
%   N_max : Maximum SH degree
%   r     : Gaussian smoothing radius [m] (half-width where W drops to 1/2); 0 = no filter
%   R     : Radius of Earth [m]
%
% Output:
%   W     : [(N_max+1) x 1] weights, W(n+1) = W_n, normalized so W_0 = 1

arguments
    N_max (1,1) double
    r (1,1) double
    R (1,1) double
end

W = ones(N_max + 1, 1);
if r <= 0
    return
end

b = log(2) / (1 - cos(r / R));
W(2) = (1 + exp(-2*b)) / (1 - exp(-2*b)) - 1/b;
for n = 1:N_max-1
    W(n+2) = -(2*n + 1) / b * W(n+1) + W(n);
    % Recursion goes unstable at high degree for small radii: truncate there
    if W(n+2) < 0 || W(n+2) > W(n+1)
        W(n+2:end) = 0;
        break
    end
end
end
