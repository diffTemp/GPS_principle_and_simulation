function [fault_detected, test_statistic, threshold] = raim_detection(observations, position, false_alarm_prob)
%RAIM_DETECTION Residual-based RAIM fault detection.
%   [fault_detected, test_statistic, threshold] =
%   RAIM_DETECTION(observations, position, false_alarm_prob)
%   performs a residual chi-square consistency test.
%
%   Inputs:
%   - observations      : observation struct array
%   - position          : receiver state guess. Supported forms:
%                         * 3x1 position ECEF
%                         * 4x1 [x;y;z;c*dt]
%                         * struct with fields pos_ecef and/or clock_bias
%   - false_alarm_prob  : scalar in (0,1), e.g. 1e-3
%
%   Outputs:
%   - fault_detected    : true if the test statistic exceeds threshold
%   - test_statistic    : sqrt(SSE / dof), using whitened residuals
%   - threshold         : sqrt(chi2inv(1-Pfa, dof) / dof)

    obs = normalize_observations(observations);
    validateattributes(false_alarm_prob, {'numeric'}, ...
        {'scalar', 'real', '>', 0, '<', 1}, mfilename, 'false_alarm_prob');

    num_satellites = numel(obs);
    if num_satellites < 5
        error('raim_detection:NotEnoughSatellites', ...
            'At least 5 satellites are required for RAIM fault detection.');
    end

    x_hat = resolve_state_guess(obs, position);
    [~, residuals, ~, ~] = ls_iteration(obs, x_hat);

    sigma_vector = estimate_measurement_sigma(obs);
    whitened_residuals = residuals ./ sigma_vector;
    dof = num_satellites - 4;

    sse = whitened_residuals.' * whitened_residuals;
    test_statistic = sqrt(sse / dof);
    threshold = sqrt(chi2_inverse_cdf(1 - false_alarm_prob, dof) / dof);
    fault_detected = test_statistic > threshold;
end

function obs = normalize_observations(observations)
    if ~isstruct(observations)
        error('raim_detection:InvalidObservations', ...
            'observations must be a struct array.');
    end

    obs = observations(:);
    if numel(obs) < 1
        error('raim_detection:EmptyObservations', ...
            'observations must not be empty.');
    end
end

function x_hat = resolve_state_guess(obs, position)
    c = 299792458;

    if isnumeric(position)
        position = double(position(:));
        if numel(position) == 4
            x_hat = position;
            return;
        end
        if numel(position) == 3
            [pos_ecef, clock_bias] = ls_position(obs, 'InitialGuess', [position; 0]);
            x_hat = [pos_ecef; c * clock_bias];
            return;
        end
    end

    if isstruct(position)
        if isfield(position, 'pos_ecef')
            pos_ecef = double(position.pos_ecef(:));
        elseif isfield(position, 'position')
            pos_ecef = double(position.position(:));
        else
            error('raim_detection:InvalidPositionStruct', ...
                'position struct must contain pos_ecef or position.');
        end

        if isfield(position, 'clock_bias')
            clock_bias_m = c * double(position.clock_bias);
        elseif isfield(position, 'clock_bias_m')
            clock_bias_m = double(position.clock_bias_m);
        else
            [~, clock_bias] = ls_position(obs, 'InitialGuess', [pos_ecef; 0]);
            clock_bias_m = c * clock_bias;
        end

        x_hat = [pos_ecef; clock_bias_m];
        return;
    end

    error('raim_detection:InvalidPositionInput', ...
        'position must be a 3x1 or 4x1 numeric vector, or a struct.');
end

function sigma_vector = estimate_measurement_sigma(obs)
    num_satellites = numel(obs);
    sigma_vector = zeros(num_satellites, 1);

    for sat_index = 1:num_satellites
        sigma_i = 5.0;

        if isfield(obs(sat_index), 'cn0') && isfinite(obs(sat_index).cn0) && obs(sat_index).cn0 > 0
            sigma_i = sigma_i * max(20 / double(obs(sat_index).cn0), 0.5);
        end

        if isfield(obs(sat_index), 'elevation') && isfinite(obs(sat_index).elevation)
            elevation = max(double(obs(sat_index).elevation), deg2rad(5));
            sigma_i = sigma_i / max(sin(elevation), 1e-3);
        end

        if isfield(obs(sat_index), 'sigma') && isfinite(obs(sat_index).sigma) && obs(sat_index).sigma > 0
            sigma_i = double(obs(sat_index).sigma);
        end

        sigma_vector(sat_index) = sigma_i;
    end
end

function x = chi2_inverse_cdf(p, dof)
    if exist('chi2inv', 'file') == 2
        x = chi2inv(p, dof);
        return;
    end

    objective = @(value) gammainc(value / 2, dof / 2, 'lower') - p;
    upper_bound = max(10, dof * 10);
    while objective(upper_bound) < 0
        upper_bound = upper_bound * 2;
    end
    x = fzero(objective, [0, upper_bound]);
end
