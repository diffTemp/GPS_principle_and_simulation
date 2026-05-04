function [fault_prn, position_excluded] = raim_identification(observations)
%RAIM_IDENTIFICATION Identify a faulty satellite by exclusion.
%   [fault_prn, position_excluded] = RAIM_IDENTIFICATION(observations)
%   excludes one satellite at a time, solves the remaining geometry, and
%   chooses the exclusion producing the minimum residual SSE.

    if ~isstruct(observations)
        error('raim_identification:InvalidObservations', ...
            'observations must be a struct array.');
    end

    obs = observations(:);
    num_satellites = numel(obs);
    if num_satellites < 6
        error('raim_identification:NotEnoughSatellites', ...
            'At least 6 satellites are required for RAIM identification.');
    end

    best_sse = inf;
    fault_prn = NaN;
    position_excluded = struct();

    for sat_index = 1:num_satellites
        keep_mask = true(num_satellites, 1);
        keep_mask(sat_index) = false;
        obs_subset = obs(keep_mask);

        [pos_ecef, clock_bias, dop, info] = ls_position(obs_subset);
        x_hat = [pos_ecef; 299792458 * clock_bias];
        [~, residuals, ~, ~] = ls_iteration(obs_subset, x_hat);
        sse = residuals.' * residuals;

        if sse < best_sse
            best_sse = sse;
            fault_prn = obs(sat_index).prn;
            position_excluded = struct();
            position_excluded.pos_ecef = pos_ecef;
            position_excluded.clock_bias = clock_bias;
            position_excluded.dop = dop;
            position_excluded.info = info;
            position_excluded.excluded_prn = fault_prn;
            position_excluded.residual_sse = sse;
        end
    end
end
