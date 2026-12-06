%% Opgave 4 - Reproductie van Monte Carlo simulaties voor 4D box integral
clear; clc; close all;

N_values = [10^2, 10^3, 10^4, 10^5, 10^6, 10^7];
sim_amount = length(N_values);

estimates = zeros(1, sim_amount);
errors = zeros(1, sim_amount);
ci_radius = zeros(1, sim_amount);

% Exacte theoretische waarde voor de 4D box integral (zie literatuur)
% exact_val = 0.4 + (26/15)*sqrt(2) - (2/3)*sqrt(3) - pi/2 + (2/3)*log(1+sqrt(2)) + (2/3)*log(2+sqrt(3));
abs_errors = zeros(1, sim_amount);


for i = 1:sim_amount
    N = N_values(i);
    
    rng('default');
    rng(1);
    U = rand(N, 4);
    X = 2 * U - 1;
    
    g = sqrt(sum(X.^2, 2));
    estimates(i) = mean(g);
    
    s = std(g);
    errors(i) = s / sqrt(N);
    ci_radius(i) = 1.96 * errors(i);

    abs_errors(i) = abs(estimates(i) - exact_val);
end

%% Opgave 4 - Figuur 1
fig = figure("Color", "w");
ax = axes(fig);
ax.Color = "w";
ax.XColor = "k";
ax.YColor = "k";
ax.FontSize = 14;

errorbar(N_values, estimates, ci_radius, 'o-', 'LineWidth', 1.5);
ax.XScale = "log";

xlabel(ax, "Aantal samples N", "Color", "k", "FontSize", 11);
ylabel(ax, "Schatting", "Color", "k", "FontSize", 11);
exportgraphics(fig, "f4_1.jpg", "BackgroundColor", "white");

%% Opgave 4 - Figuur 2
fig = figure("Color", "w");
ax = axes(fig);
ax.Color = "w";
ax.XColor = "k";
ax.YColor = "k";
ax.FontSize = 14;

ref_line = errors(1) * sqrt(N_values(1)) * (N_values.^(-0.5));

loglog(N_values, errors, 'o-', 'Color', 'blue');
hold on;
loglog(N_values, ref_line, '--', 'Color', 'red');
loglog(N_values, abs_errors, 'm.');
hold off;

xlim([50, 2e7]);
ylim([1e-4, 0.1]);
xlabel(ax, "Aantal samples N", "Color", "k", "FontSize", 11);
ylabel(ax, "Fout", "Color", "k", "FontSize", 11);



