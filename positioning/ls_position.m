function [pos_ecef, clock_bias, dop, info] = ls_position(observations, varargin)
%LS_POSITION Solve GPS receiver position by iterative least squares.

    parser = inputParser();
    parser.addParameter('InitialGuess', [0; 0; 0; 0], @(x) isnumeric(x) && numel(x) == 4);
    parser.addParameter('MaxIter', 10, @(x) isnumeric(x) && isscalar(x) && x >= 1);
    parser.addParameter('Tolerance', 1e-4, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.parse(varargin{:});

    x_hat = double(parser.Results.InitialGuess(:));
    max_iter = double(parser.Results.MaxIter);
    tolerance = double(parser.Results.Tolerance);

    obs = observations(:);
    if numel(obs) < 4
        error('ls_position:NotEnoughSatellites', ...
            'At least 4 satellites are required for positioning.');
    end

    if norm(x_hat(1:3)) < 1
        x_hat(1:3) = [6378137; 0; 0];
    end

    delta_norm_history = zeros(max_iter, 1);
    residual_rms_history = zeros(max_iter, 1);
    converged = false;

    for iter = 1:max_iter
        [delta_x, residuals, G, H] = ls_iteration(obs, x_hat);
        x_hat = x_hat + delta_x;

        delta_norm_history(iter) = norm(delta_x);
        residual_rms_history(iter) = sqrt(mean(residuals .^ 2));

        if delta_norm_history(iter) < tolerance
            converged = true;
            break;
        end
    end

    pos_ecef = x_hat(1:3);
    c = 299792458;
    clock_bias = x_hat(4) / c;
    dop = compute_dop(H, pos_ecef);

    info = struct();
    info.iterations = iter;
    info.converged = converged;
    info.final_state = x_hat;
    info.final_residuals = residuals;
    info.final_residual_rms = residual_rms_history(iter);
    info.final_delta_norm = delta_norm_history(iter);
    info.delta_norm_history = delta_norm_history(1:iter);
    info.residual_rms_history = residual_rms_history(1:iter);
    info.G = G;
    info.H = H;

    if ~converged
        warning('ls_position:NotConverged', ...
            'Least-squares positioning did not converge within %d iterations.', max_iter);
    end
end
