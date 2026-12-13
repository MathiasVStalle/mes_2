function samples = MetropolisMCMC(measurments)
    N = 1e5;
    beta = 1;
    mu0 = 23.2;
    variance = 3;
    measurments = measurments(:)';

    prior = @(x) (1 / sqrt(2 * pi * variance)) * exp(-(x - mu0)^2 / (2 * variance));
    likelihood = @(x) prod((1 ./ sqrt(2 * pi * variance)) .* exp(-(x - measurments).^2 / (2 * variance)));
    q = @(x, x_n) (1 / sqrt(2 * pi * beta^2)) * exp(-(x - x_n)^2 / (2 * beta^2));
    
    x_prev = mu0 + sqrt(variance) * randn();
    samples = zeros(N + 1, 1);
    samples(1) = x_prev;

    for n = 1:N
        x_curr = x_prev + beta * randn();
        alpha = min(1, (likelihood(x_curr) * prior(x_curr) * q(x_prev, x_curr)) / ...
            (likelihood(x_prev) * prior(x_prev) * q(x_curr, x_prev)));

        u = rand();
        if alpha >= u
            x_prev = x_curr;
        end

        samples(n + 1) = x_prev;
    end
end