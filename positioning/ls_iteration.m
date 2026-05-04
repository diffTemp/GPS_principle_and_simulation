function [delta_x, residuals, G, H] = ls_iteration(observations, x_hat)
%LS_ITERATION Perform one Newton-Raphson least-squares positioning step.
%   x_hat = [x; y; z; c*dt_u], where the clock term is in meters.

    obs = normalize_observations(observations);
    validateattributes(x_hat, {'numeric'}, {'vector', 'numel', 4, 'real'}, ...
        mfilename, 'x_hat');

    if numel(obs) < 4
        error('ls_iteration:NotEnoughSatellites', ...
            'At least 4 observations are required.');
    end

    x_hat = double(x_hat(:));
    num_satellites = numel(obs);
    residuals = zeros(num_satellites, 1);
    G = zeros(num_satellites, 4);

    for sat_index = 1:num_satellites
        sat_pos = double(obs(sat_index).sat_pos(:));
        line_of_sight = sat_pos - x_hat(1:3);
        geometric_range = norm(line_of_sight);

        if geometric_range <= eps
            error('ls_iteration:DegenerateGeometry', ...
                'Geometric range is too small for satellite %d.', sat_index);
        end

        unit_vector = line_of_sight / geometric_range;
        predicted_pseudorange = geometric_range + x_hat(4);
        residuals(sat_index) = double(obs(sat_index).pseudorange) - predicted_pseudorange;
        G(sat_index, :) = [-unit_vector.', 1];
    end

    normal_matrix = G.' * G;
    if rcond(normal_matrix) < 1e-12
        error('ls_iteration:IllConditioned', ...
            'Geometry matrix is singular or ill-conditioned.');
    end

    H = inv(normal_matrix);
    delta_x = H * G.' * residuals;
end

function obs = normalize_observations(observations)
    if ~isstruct(observations)
        error('ls_iteration:InvalidObservations', ...
            'observations must be a struct array.');
    end

    obs = observations(:);
    required_fields = {'pseudorange', 'sat_pos'};
    for sat_index = 1:numel(obs)
        for field_index = 1:numel(required_fields)
            if ~isfield(obs(sat_index), required_fields{field_index})
                error('ls_iteration:MissingField', ...
                    'Observation %d is missing field "%s".', ...
                    sat_index, required_fields{field_index});
            end
        end
    end
end
