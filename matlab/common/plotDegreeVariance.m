function fig = plotDegreeVariance(degrees, sigma_n_2, title_str)
% plotDegreeVariance Plots SH degree variance on a log y-axis.
% Sourced from HW5.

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
