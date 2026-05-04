function [HPL, VPL] = compute_protection_levels(observations, slope_threshold)
%COMPUTE_PROTECTION_LEVELS Compute approximate horizontal/vertical protection levels.
%   [HPL, VPL] = COMPUTE_PROTECTION_LEVELS(observations, slope_threshold)
%   uses an ARP-style approximation:
%     HPL = K * sigma * sqrt(P_ENU(1,1) + P_ENU(2,2))
%     VPL = K * sigma * sqrt(P_ENU(3,3))
%   where sigma is the representative pseudorange standard deviation.

    if nargin < 2 || isempty(slope_threshold)
        slope_threshold = 6.0;
    end

    if ~isstruct(observations) || numel(observations) < 4
        error('compute_protection_levels:InvalidObservations', ...
            'At least 4 observations are required.');
    end

    validateattributes(slope_threshold, {'numeric'}, {'scalar', 'real', 'positive'}, ...
        mfilename, 'slope_threshold');

    [pos_ecef, ~] = ls_position(observations);
    x_hat = [pos_ecef; 299792458 * 0];
    [~, ~, ~, H] = ls_iteration(observations, x_hat);

    [lat, lon, ~] = ecef_to_lla(pos_ecef);
    R = ecef_to_enu_matrix(lat, lon);
    H_enu = R * H(1:3, 1:3) * R.';

    sigma_rep = representative_sigma(observations);
    HPL = slope_threshold * sigma_rep * sqrt(H_enu(1, 1) + H_enu(2, 2));
    VPL = slope_threshold * sigma_rep * sqrt(H_enu(3, 3));
end

function sigma_rep = representative_sigma(observations)
    sigma_values = zeros(numel(observations), 1);
    for sat_index = 1:numel(observations)
        sigma_i = 5.0;
        if isfield(observations(sat_index), 'cn0') && isfinite(observations(sat_index).cn0) && observations(sat_index).cn0 > 0
            sigma_i = sigma_i * max(20 / double(observations(sat_index).cn0), 0.5);
        end
        if isfield(observations(sat_index), 'elevation') && isfinite(observations(sat_index).elevation)
            sigma_i = sigma_i / max(sin(max(double(observations(sat_index).elevation), deg2rad(5))), 1e-3);
        end
        sigma_values(sat_index) = sigma_i;
    end
    sigma_rep = mean(sigma_values);
end
