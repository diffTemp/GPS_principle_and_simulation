function [pos_ecef, clock_bias, dop, info] = ls_position_weighted(observations, varargin)
%LS_POSITION_WEIGHTED Solve GPS receiver position by weighted least squares.

    parser = inputParser();
    parser.addParameter('InitialGuess', [0; 0; 0; 0], @(x) isnumeric(x) && numel(x) == 4);
    parser.addParameter('MaxIter', 10, @(x) isnumeric(x) && isscalar(x) && x >= 1);
    parser.addParameter('Tolerance', 1e-4, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Sigma0', 5, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.parse(varargin{:});

    obs = observations(:);
    if numel(obs) < 4
        error('ls_position_weighted:NotEnoughSatellites', ...
            'At least 4 satellites are required for positioning.');
    end

    x_hat = double(parser.Results.InitialGuess(:));
    if norm(x_hat(1:3)) < 1
        x_hat(1:3) = [6378137; 0; 0];
    end

    max_iter = double(parser.Results.MaxIter);
    tolerance = double(parser.Results.Tolerance);
    sigma0 = double(parser.Results.Sigma0);

    delta_norm_history = zeros(max_iter, 1);
    residual_rms_history = zeros(max_iter, 1);
    converged = false;

    for iter = 1:max_iter
        [delta_x, residuals, G, H, sigma_vector] = weighted_iteration(obs, x_hat, sigma0);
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
    info.sigma = sigma_vector;

    if ~converged
        warning('ls_position_weighted:NotConverged', ...
            'Weighted least-squares positioning did not converge within %d iterations.', max_iter);
    end
end

function [delta_x, residuals, G, H, sigma_vector] = weighted_iteration(obs, x_hat, sigma0)
    num_satellites = numel(obs);
    residuals = zeros(num_satellites, 1);
    G = zeros(num_satellites, 4);
    sigma_vector = zeros(num_satellites, 1);

    for sat_index = 1:num_satellites
        sat_pos = double(obs(sat_index).sat_pos(:));
        line_of_sight = sat_pos - x_hat(1:3);
        geometric_range = norm(line_of_sight);
        unit_vector = line_of_sight / geometric_range;

        predicted_pseudorange = geometric_range + x_hat(4);
        residuals(sat_index) = double(obs(sat_index).pseudorange) - predicted_pseudorange;
        G(sat_index, :) = [-unit_vector.', 1];

        elevation = get_observation_elevation(obs(sat_index), x_hat(1:3));
        sigma_vector(sat_index) = sigma0 / max(sin(max(elevation, deg2rad(5))), 1e-3);
    end

    W = diag(1 ./ max(sigma_vector .^ 2, eps));
    normal_matrix = G.' * W * G;
    if rcond(normal_matrix) < 1e-12
        error('ls_position_weighted:IllConditioned', ...
            'Weighted geometry matrix is singular or ill-conditioned.');
    end

    H = inv(normal_matrix);
    delta_x = H * G.' * W * residuals;
end

function elevation = get_observation_elevation(observation, user_ecef)
    if isfield(observation, 'elevation') && isfinite(observation.elevation)
        elevation = double(observation.elevation);
        return;
    end

    enu = ecef_to_enu(observation.sat_pos, user_ecef);
    elevation = atan2(enu(3), hypot(enu(1), enu(2)));
end
