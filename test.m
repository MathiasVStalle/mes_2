%% Opgave 4 - Monte Carlo integratie
clear; clc; close all;

N_values = 10.^(2:7);
M = 10;

exact = (4/5) * integral3(@(x,y,z) sqrt(1 + x.^2 + y.^2 + z.^2), 0, 1, 0, 1, 0, 1);

estimates = zeros(length(N_values), 1);
std_errors = zeros(length(N_values), 1);
abs_errors = zeros(length(N_values), M);

for i = 1:length(N_values)
    rng(1, "twister"); % "default" werd aangegeven als geen geldig generator type, daarom "twister" gebruikt
    N = N_values(i);
    
    for j = 1:M
        U = rand(N, 4);
        X = 2*U - 1;
        g = sqrt(sum(X.^2, 2));
        E = mean(g);
        
        SE = std(g) / sqrt(N);
        abs_errors(i,j) = abs(E - exact);
        
        if j == 1
            estimates(i) = E;
            std_errors(i) = SE;
        end
    end
end

%% Opgave 4 - Figuur 1: Schatting van de integraal

fig = figure("Color", "w", "Units", "pixels", "Position", [100, 100, 560, 420]);
ax = axes(fig);
ax.Color = "w";
ax.XColor = "k";
ax.YColor = "k";
ax.FontSize = 14;

errorbar(N_values, estimates, 1.96*std_errors, 'o', 'LineWidth', 1.2);
ax.XScale = "log";

xlim([50, 2e7]);
ylim([1.10, 1.15]);
xlabel(ax, "Aantal samples N", "Color", "k", "FontSize", 11);
ylabel(ax, "Schatting", "Color", "k", "FontSize", 11);
theme(fig,"light")
exportgraphics(fig, "f4_1.jpg", "BackgroundColor", "white");

%% Opgave 4 - Figuur 2: Standaardfout en werkelijke fout
fig = figure("Color", "w", "Units", "pixels", "Position", [100, 100, 560, 420]);
ax = axes(fig);
ax.Color = "w";
ax.XColor = "k";
ax.YColor = "k";
ax.FontSize = 14;

reference = 0.15 ./ sqrt(N_values);

loglog(N_values, std_errors, '.-', 'LineWidth', 1.2, 'Color', '#29aae6');
hold on;
loglog(N_values, reference, '--', 'Color', [1 0.5 0], 'LineWidth', 1.2);
for j = 1:M
    loglog(N_values, abs_errors(:,j), 'm.');
end
hold off;

xlim([50, 2e7]);
ylim([1e-6, 0.1]);

xlabel(ax, "Aantal samples N", "Color", "k", "FontSize", 11);
ylabel(ax, "Fout", "Color", "k", "FontSize", 11);
theme(fig,"light")
exportgraphics(fig, "f4_2.jpg", "BackgroundColor", "white");

%% Opgave 5 - Accept-Reject Algoritme voor het genereren van samples uit f(x)
clear; clc; close all;
rng(1, "twister");

N = 1e5;

samples = zeros(1, N);
accepted = 0;
total = 0;

f = @(x) (1 / sqrt(2*pi)) * exp((-x.^2) / 2);
df = @(x) (1 / sqrt(2*pi)) * exp((-x.^2) / 2) .* (-x);

while accepted < N
    total = total + 1;
    
    sample = sample_g(1, f, df);
    u = rand();
    
    if u <= f(sample) / g_eval(sample, f, df)
        accepted = accepted + 1;
        samples(accepted) = sample;
    end
end

perc = (accepted / total) * 100;
fprintf('Total: %d\n', total);
fprintf('Accepted: %d\n', accepted);
fprintf('Percentage: %.2f%%\n', perc);

%% Opgave 5 - g(x)
fig = figure('Color', 'w');

% histogram(samples, 100, 'Normalization', 'pdf', 'DisplayName', 'Gegenereerde Samples');
% hold on;
x_values = linspace(-10, 10, 1000);
plot(x_values, f(x_values), 'r-', 'LineWidth', 2, 'DisplayName', 'f(x)');
hold on
plot(x_values, arrayfun(@(x) g_eval(x, f, df), x_values), 'b--', 'LineWidth', 1.5, 'DisplayName', 'g(x)');

xlabel('x'); 
ylabel('Kansdichtheid');
legend('Location', 'northeast');
theme(fig,"light")
grid on;

exportgraphics(fig, "f5_1.jpg", "BackgroundColor", "white");

%% Opgave 7 - Kolomogorov-Smirnov test
samples = samples(:);
N = length(samples);
alpha = 0.05;

x_sorted = sort(samples(:));
R = 0.5 * (1 + erf(x_sorted / sqrt(2)));

D_plus  = max((1:N)'/N - R);
D_minus = max(R - (0:N-1)'/N);
D_N     = max(D_plus, D_minus);

D_alpha = 1.36 / sqrt(N);
result = double(D_N > D_alpha);
fprintf('Resultaat: %d (0 = H0 aanvaard, 1 = H0 verworpen)\n', result);
fprintf('D_N = %.5f (kritieke waarde = %.5f)\n', D_N, D_alpha);

% Visuele controle
fig = figure('Color', 'w');

stairs(x_sorted, (1:N)'/N, 'b-', 'LineWidth', 1.5); 
hold on;
x_values = linspace(-4, 4, 500);
plot(x_values, 0.5 * (1 + erf(x_values / sqrt(2))), 'r--', 'LineWidth', 1.5);
hold off;

legend('Empirische CDF', 'Theoretische CDF', 'Location', 'northwest');
xlabel('x'); ylabel('F(x)');
grid on;
theme(fig,"light")
exportgraphics(fig, "f7_1.jpg", "BackgroundColor", "white");


%% Opgave 8 - Wienerproces
clear; clc; close all;
rng(1, "twister");

h = 1e-2;
N = 1e6;
M = 250;
t = (0:M)' * h;

W = zeros(M + 1, N);

square_root = sqrt(h);
for i = 1:M
    Z = randn(1, N);
    W(i + 1, :) = W(i, :) + Z * square_root;
end

mean = mean(W, 2);
variance  = var(W, 0, 2);

% Opgave 8 - Figuur 1
fig = figure('Color', 'w');
plot(t, W(:, 1:100), 'LineWidth', 0.8);
grid on;
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('W(t_i)', 'FontSize', 11);
exportgraphics(fig, "f8_1.jpg", "BackgroundColor", "white");

% Opgave 8 - Figuur 2
fig = figure('Color', 'w');

subplot(2, 1, 1);

plot(t, mean, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefgemiddelde');
hold on;
yline(0, 'r--', 'LineWidth', 1.2, 'DisplayName', 'y = 0');
hold off;
grid on;

ylim([-0.02, 0.02]);
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Gemiddelde', 'FontSize', 11);
legend('Location', 'northeast');

subplot(2, 1, 2);

plot(t, variance, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Variantie');
hold on;
plot(t, t, 'r--', 'LineWidth', 1.2, 'DisplayName', 'y = t');
hold off;
grid on;

xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Variantie', 'FontSize', 11);
legend('Location', 'northwest');

theme(fig,"light");
exportgraphics(fig, "f8_2.jpg", "BackgroundColor", "white");


%% Opgave 9 - Geometrische Brownse beweging
clear; clc; close all;

h = 1e-2;
M = 250;
t = (0:M)' * h;
N_values = [1e5, 1e6];

means = zeros(M + 1, length(N_values));
variances  = zeros(M + 1, length(N_values));
square_root = sqrt(h);

for idx = 1:length(N_values)
    rng(1, "twister");
    N = N_values(idx);
    
    W = ones(M + 1, N);
    
    for i = 1:M
        Z = randn(1, N);
        W(i + 1, :) = W(i, :) + W(i, :) .* (Z * square_root);
    end
    
    means(:, idx) = mean(W, 2);
    variances(:, idx)  = var(W, 0, 2);
end

% Opgave 9 - Gemiddelde en variantie voor N = 10^5 en N = 10^6
fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 560, 420]);

subplot(2, 1, 1);

plot(t, means(:, 1), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefgemiddelde (N = 10^5)');
hold on;
plot(t, means(:, 2), 'g--', 'LineWidth', 1.5, 'DisplayName', 'Steekproefgemiddelde (N = 10^6)');
hold off;

grid on;
xlim([0, 2.5]);
ylim([0.95, 1.05]);
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Gemiddelde', 'FontSize', 11);
legend('Location', 'southeast');

subplot(2, 1, 2);

plot(t, variances(:, 1), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Steekproefvariantie (N = 10^5)');
hold on;
plot(t, variances(:, 2), 'g--', 'LineWidth', 1.5, 'DisplayName', 'Steekproefvariantie (N = 10^6)');
hold off;

grid on;
xlim([0, 2.5]);
xlabel('Tijd t_i', 'FontSize', 11);
ylabel('Variantie', 'FontSize', 11);
legend('Location', 'southeast');

theme(fig, "light");
exportgraphics(fig, "f9_2.jpg", "BackgroundColor", "white");

%% Opgave 16
clear; clc; close all;
rng(1, 'twister');

theta = 25.0;
samples = MetropolisMCMC(theta);

mu0 = 23.2;
mu0 = (theta + mu0) / 2;
variance = 3;
variance = variance / 2;
f = @(x) (1 / sqrt(2 * pi * variance)) .* exp(-(x - mu0).^2 / (2 * variance));

fprintf('Theoretisch gemiddelde: %.4f, MCMC-gemiddelde: %.4f\n', mu0, mean(samples));
fprintf('Theoretische variantie: %.4f, MCMC-variantie:  %.4f\n', variance, var(samples));

fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 560, 420]);
histogram(samples, 100, 'Normalization', 'pdf', 'FaceColor', 'b', 'EdgeColor', 'none');
hold on;

x_values = linspace(min(samples), max(samples), 400);
plot(x_values, f(x_values), 'r-', 'LineWidth', 2);
hold off;

grid on;
xlabel('x', 'FontSize', 11);
ylabel('f(x)', 'FontSize', 11);

theme(fig, "light");
exportgraphics(fig, "f16_1.jpg", "BackgroundColor", "white");

%% Opgave 17
clear; clc; close all;
rng(1, 'twister');

measurements = [20.3, 21.3, 18.4, 17.4, 18.7, 17.9];
samples = MetropolisMCMC(measurements);

fprintf('gemiddelde: %.4f\n', mean(samples));
fprintf('variantie:  %.4f\n', var(samples));


fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 560, 420]);
ax = axes(fig);
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
ax.FontSize = 12;

histogram(ax, samples, 100, 'Normalization', 'pdf', 'FaceColor', 'b', 'EdgeColor', 'none');
grid(ax, 'on');
xlabel(ax, 'Temperatuur x (°C)', 'Color', 'k', 'FontSize', 11);
ylabel(ax, 'f(x)', 'Color', 'k', 'FontSize', 11);

theme(fig, "light");
exportgraphics(fig, 'f17_1.jpg', 'BackgroundColor', 'white');


