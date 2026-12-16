function X = sample_g(num_samples, f_handle, df_handle)
    x_points = [-10, -4.5, -1, 0, 1, 4.5, 10];
    y_points = g_eval(x_points, f_handle, df_handle);

    widths = diff(x_points);
    slopes = diff(y_points) ./ widths;

    % Bepaal in welk interval elke sample valt
    A_i = widths .* (y_points(1:end-1) + y_points(2:end)) / 2;
    A_tot = sum(A_i);
    p_i = A_i / A_tot;
    C = [0, cumsum(p_i)];
    U = rand(1, num_samples);
    [~, ~, interval_idx] = histcounts(U, C);

    % Los de inversie op voor elke sample
    X = zeros(1, num_samples);
    for k = 1:num_samples
        u = U(k);
        idx = interval_idx(k);
        
        x_start = x_points(idx);
        y_start = y_points(idx);
        slope = slopes(idx);
        C_start = C(idx);
        
        rest = A_tot * (u - C_start);
        
        % Kwadratisch segment (slope*dx^2/2 + y_start*dx = rest)
        disc = y_start^2 + 2 * slope * rest;
        dx = (-y_start + sqrt(disc)) / slope;
        
        X(k) = x_start + dx;
    end
end