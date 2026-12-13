function y = g_eval(x, f_handle, df_handle)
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
    y = interp1(x_points, y_points, x, 'linear', 'extrap');
end