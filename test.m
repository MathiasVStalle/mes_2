%% Opgave 4 - Monte Carlo integratie
clear; close all; clc;

N_values = 10.^(2:7);
I_exact = 1.1218996187;

sigma = sqrt(4/3 - I_exact^2);
M = 10;

estimates = zeros(length(N_values), 1);
standard_errors = zeros(length(N_values), 1);
errors = zeros(length(N_values), M);

for i = 1:length(N_values)
    N = N_values(i);
    rng(1, "twister");
    
    for j = 1:M
        U = rand(N, 4);
        X = 2*U - 1;
        g = sqrt(sum(X.^2, 2));
        I_N = mean(g);
        
        SE = std(g) / sqrt(N);
        errors(i,j) = abs(I_N - I_exact);
        
        % Figuur 1: Schatting van de integraal
        if j == 1
            estimates(i) = I_N;
            standard_errors(i) = SE;
        end
    end
end

%% Opgave 4 - Figuur 1: Schatting van de integraal

fig = figure("Color", "w");
ax = axes(fig);
ax.Color = "w";
ax.XColor = "k";
ax.YColor = "k";
ax.FontSize = 14;

errorbar(N_values, estimates, 1.96*standard_errors, 'o-', 'LineWidth', 1.5);
ax.XScale = "log";

xlabel(ax, "Aantal samples N", "Color", "k", "FontSize", 11);
ylabel(ax, "Schatting", "Color", "k", "FontSize", 11);
exportgraphics(fig, "f4_1.jpg", "BackgroundColor", "white");

%% Opgave 4 - Figuur 2: Standaardfout en werkelijke fout
fig = figure("Color", "w");
ax = axes(fig);
ax.Color = "w";
ax.XColor = "k";
ax.YColor = "k";
ax.FontSize = 14;

% Theoretische standaardfout
ref_line = sigma * 0.7 ./ sqrt(N_values);

loglog(N_values, standard_errors, 'b.-', 'LineWidth', 1.2);
hold on;
loglog(N_values, ref_line, '--', 'Color', [1 0.5 0], 'LineWidth', 1.2);
for j = 1:M
    loglog(N_values, errors(:,j), 'm.');
end

hold off;
xlim([50, 2e7]);
ylim([1e-6, 0.1]);
xlabel(ax, "Aantal samples N", "Color", "k", "FontSize", 11);
ylabel(ax, "Fout", "Color", "k", "FontSize", 11);
exportgraphics(fig, "f4_2.jpg", "BackgroundColor", "white");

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

%% Opgave 7 - Kolomogorov-Smirnov test
samples = samples(:);
N = length(samples);
alpha = 0.05;

x_sorted = sort(samples(:));
R = 0.5 * (1 + erf(x_sorted / sqrt(2)));

D_plus  = max((1:N)'/N - R);
D_minus = max(R - (0:N-1)'/N);
D_N     = max(D_plus, D_minus);

D_alpha = 1.3581 / sqrt(N);
result = double(D_N > D_alpha);
fprintf('Kolmogorov-Smirnov test resultaat: %d (0 = H0 aanvaard, 1 = H0 verworpen)\n', result);
fprintf('Toetsingsgrootheid D_N = %.5f (kritieke waarde = %.5f)\n', D_N, D_alpha);

% Visuele controle
figure('Color', 'w');
stairs(x_sorted, (1:N)'/N, 'b-', 'LineWidth', 1.5); 
hold on;
x_grid = linspace(-4, 4, 500);
plot(x_grid, 0.5 * (1 + erf(x_grid / sqrt(2))), 'r--', 'LineWidth', 1.5);
hold off;
legend('Empirische CDF', 'Theoretische CDF', 'Location', 'northwest');
xlabel('x'); ylabel('F(x)');
grid on;


%% Opgave 8 - Wienerproces
clear; clc; close all;
rng(1, "twister");

h = 1e-2;
N = 1e6;
M = 250;
t = (0:M)' * h;

W = zeros(M + 1, N);

sqrt_h = sqrt(h);
for i = 1:M
    Z = randn(1, N);
    W(i + 1, :) = W(i, :) + Z * sqrt_h;
end

sample_mean = mean(W, 2);
sample_var  = var(W, 0, 2);

% Opgave 8 - Figuur 1
figure('Color', 'w');
plot(t, W(:, 1:100), 'LineWidth', 0.8);
grid on;
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('W(t_i)', 'FontSize', 11);
exportgraphics(gcf, "f8_1.jpg", "BackgroundColor", "white");

% Opgave 8 - Figuur 2
figure('Color', 'w');

subplot(2, 1, 1);
plot(t, sample_mean, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefgemiddelde');
hold on;
yline(0, 'r--', 'LineWidth', 1.2);
hold off;
grid on;

ylim([-0.02, 0.02]);
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Gemiddelde', 'FontSize', 11);
legend('Location', 'northeast');

subplot(2, 1, 2);
plot(t, sample_var, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefvariantie');
hold on;
plot(t, t, 'r--', 'LineWidth', 1.2);
hold off;
grid on;
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Variantie', 'FontSize', 11);
legend('Location', 'northwest');

exportgraphics(gcf, "f8_2.jpg", "BackgroundColor", "white");


%% Opgave 9 - Multiplicatief proces (slide 20)
clear; clc; close all;

h = 1e-2;
M = 250;
t = (0:M)' * h;
N_values = [1e5, 1e6];

sample_means = zeros(M + 1, length(N_values));
sample_vars  = zeros(M + 1, length(N_values));
sqrt_h = sqrt(h);

for idx = 1:length(N_values)
    N = N_values(idx);
    rng(1, "twister");
    
    W = ones(M + 1, N);
    
    for i = 1:M
        Z = randn(1, N);
        W(i + 1, :) = W(i, :) .* (Z * sqrt_h);
    end
    
    sample_means(:, idx) = mean(W, 2);
    sample_vars(:, idx)  = var(W, 0, 2);
end

% Opgave 9 - Gemiddelde en variantie voor N = 10^5 en N = 10^6
fig = figure('Color', 'w');

subplot(2, 1, 1);
plot(t, sample_means(:, 1), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefgemiddelde (N = 10^5)');
hold on;
plot(t, sample_means(:, 2), 'g--', 'LineWidth', 1.5, 'DisplayName', 'Steekproefgemiddelde (N = 10^6)');
hold off;
grid on;
xlim([0, 0.1]);
ylim([-0.05, 1.05]);
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Gemiddelde', 'FontSize', 11);
legend('Location', 'northeast');

subplot(2, 1, 2);
plot(t, sample_vars(:, 1), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefvariantie (N = 10^5)');
hold on;
plot(t, sample_vars(:, 2), 'g--', 'LineWidth', 1.5, 'DisplayName', 'Steekproefvariantie (N = 10^6)');
hold off;
grid on;
xlim([0, 0.1]);
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Variantie', 'FontSize', 11);
legend('Location', 'northeast');

exportgraphics(fig, "f9_2.jpg", "BackgroundColor", "white");


