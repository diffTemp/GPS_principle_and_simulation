function ekf = ekf_update(ekf, observations)
%EKF_UPDATE EKF measurement update using pseudorange observations.
%   Observations can contain any positive number of satellites; if empty,
%   the filter state is left unchanged after the prediction step.

    if isempty(observations)
        ekf.last_innovation = [];
        ekf.last_S = [];
        ekf.last_K = [];
        ekf.last_H = [];
        ekf.last_updated = false;
        ekf.last_num_sats = 0;
        return;
    end

    if ~isstruct(observations)
        error('ekf_update:InvalidObservations', ...
            'observations must be a struct array.');
    end

    obs = observations(:);
    num_satellites = numel(obs);
    z = zeros(num_satellites, 1);
    h = zeros(num_satellites, 1);
    H = zeros(num_satellites, 8);
    sigma_vector = zeros(num_satellites, 1);

    for sat_index = 1:num_satellites
        sat_pos = double(obs(sat_index).sat_pos(:));
        line_of_sight = sat_pos - ekf.x(1:3);
        geometric_range = norm(line_of_sight);

        if geometric_range <= eps
            error('ekf_update:DegenerateGeometry', ...
                'Geometric range is too small at satellite %d.', sat_index);
        end

        unit_vector = line_of_sight / geometric_range;
        z(sat_index) = double(obs(sat_index).pseudorange);
        h(sat_index) = geometric_range + ekf.x(7);
        H(sat_index, :) = [-unit_vector.', 0, 0, 0, 1, 0];
        sigma_vector(sat_index) = compute_measurement_sigma(obs(sat_index), ekf, ekf.x(1:3));
    end

    R = diag(max(sigma_vector .^ 2, eps));
    innovation = z - h;
    S = H * ekf.P * H.' + R;

    if rcond(S) < 1e-12
        error('ekf_update:InnovationSingular', ...
            'Innovation covariance is singular or ill-conditioned.');
    end

    K = ekf.P * H.' / S;
    I = eye(size(ekf.P));

    ekf.x = ekf.x + K * innovation;
    ekf.P = (I - K * H) * ekf.P * (I - K * H).' + K * R * K.';
    ekf.P = 0.5 * (ekf.P + ekf.P.');

    ekf.last_innovation = innovation;
    ekf.last_S = S;
    ekf.last_K = K;
    ekf.last_H = H;
    ekf.last_updated = true;
    ekf.last_num_sats = num_satellites;
end

function sigma_m = compute_measurement_sigma(observation, ekf, user_ecef)
    if isfield(observation, 'elevation') && isfinite(observation.elevation)
        elevation = double(observation.elevation);
    else
        elevation = compute_elevation_from_state(observation.sat_pos, user_ecef);
    end

    elevation = max(elevation, deg2rad(5));
    sigma_m = ekf.R_base / sin(elevation);

    if isfield(observation, 'cn0') && isfinite(observation.cn0) && observation.cn0 > 0
        sigma_m = sigma_m * max(20 / double(observation.cn0), 0.5);
    end
end

function elevation = compute_elevation_from_state(sat_pos, user_ecef)
    user_ecef = double(user_ecef(:));
    sat_pos = double(sat_pos(:));
    enu = ecef_to_enu(sat_pos, user_ecef);
    elevation = atan2(enu(3), hypot(enu(1), enu(2)));
end
