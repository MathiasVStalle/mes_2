%% Opgave 5 - Accept-Reject Algoritme voor het genereren van samples uit f(x)
clear; close all; clc;
rng(1, "twister");

N = 1e5;

samples = zeros(1, N);
accepted = 0;
proposals = 0;

f = @(x) (1 / sqrt(2*pi)) * exp((-x.^2) / 2);
df = @(x) (1 / sqrt(2*pi)) * exp((-x.^2) / 2) .* (-x);

x_points = [-10, -4.5, -1, 0, 1, 4.5, 10];
y_points = g_eval(x_points, f, df);

while accepted < N
    proposals = proposals + 1;
    
    samp = sample_g(1, x_points, y_points);
    u = rand();
    
    if u <= f(samp) / g_eval(samp, f, df)
        accepted = accepted + 1;
        samples(accepted) = samp;
    end
end

acceptance_rate = (accepted / proposals) * 100;
fprintf('Proposals: %d\n', proposals);
fprintf('Accepted: %d\n', accepted);
fprintf('Acceptence rate: %.2f%%\n', acceptance_rate);

%% Visualisatie van het resultaat
figure('Color', 'w');
histogram(samples, 100, 'Normalization', 'pdf', 'DisplayName', 'Gegenereerde Samples');
hold on;
x_grid = linspace(-10, 10, 1000);
plot(x_grid, f(x_grid), 'r-', 'LineWidth', 2, 'DisplayName', 'Theoretische f(x)');
plot(x_grid, arrayfun(@(x) g_eval(x, f, df), x_grid), 'k--', 'LineWidth', 1.5, 'DisplayName', 'Bovengrens g(x)');
xlabel('x'); ylabel('Kansdichtheid');
title(sprintf('Accept-Reject Sampling (Aanvaardingspercentage: %.2f%%)', acceptance_rate));
legend('Location', 'northeast');
grid on;
