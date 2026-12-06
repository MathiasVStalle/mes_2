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

%% Opgave 5
clear; close all; clc;
rng(1, "twister");

N = 1e5;

samples = zeros(1, N);
accepted = 0;
proposals = 0;

f = @(x) (1 / sqrt(2*pi)) * exp((-x.^2) / 2);
df = @(x) (1 / sqrt(2*pi)) * exp((-x.^2) / 2) .* (-x);

function gx = g_eval(x, f_handle, df_handle)
    x_points = [-10, -4.5, -1, 0, 1, 4.5, 10];
    y_points = zeros(size(x_points));

    for i = 1:length(x_points)
        y_points(i) = f_handle(x_points(i));
    end

    % Raaklijn / overgang bij -1 en 0
    rico = df_handle(-1);
    y0 = f_handle(-1) + rico * (0 - (-1));
    y_points(4) = y0;

    % Lineaire interpolatie
    gx = interp1(x_points, y_points, x, 'linear', 'extrap');
end

function X = sample_g(num_samples, x_nodes, y_nodes)
    dx = diff(x_nodes);
    a = diff(y_nodes) ./ dx;
    
    A_i = dx .* (y_nodes(1:end-1) + y_nodes(2:end)) / 2; % TODO: Check if this is correct for trapezoidal area
    A_tot = sum(A_i);
    p_i = A_i / A_tot;
    
    C = [0, cumsum(p_i)];
    U = rand(1, num_samples);
    [~, ~, interval_idx] = histcounts(U, C);
    
    X = zeros(1, num_samples);
    for k = 1:num_samples
        i = interval_idx(k);
        u = U(k);
        
        x_start = x_nodes(i);
        y_start = y_nodes(i);
        
        a_val   = a(i);
        C_start = C(i);
        
        u_rem = A_tot * (u - C_start);
        
        if abs(a_val) < 1e-12
            % Lineair (horizontaal segment)
            dX = u_rem / y_start;
        else
            % Kwadratisch segment
            disc = y_start^2 + 2 * a_val * u_rem;
            dX = (-y_start + sqrt(disc)) / a_val;
        end
        
        X(k) = x_start + dX;
    end
end

%% Draw f and g
x = -10:0.1:10;
y_f = f(x);
y_g = g_eval(x, f, df);

figure;
plot(x, y_f, 'b-', 'LineWidth', 2);
hold on;
plot(x, y_g, 'r--', 'LineWidth', 2);
xlabel('x');
ylabel('y');
legend('f(x)', 'g(x)');
grid on;

exportgraphics(gcf, "f5_1.jpg", "BackgroundColor", "white");
