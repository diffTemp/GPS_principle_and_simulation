function corrected_obs = apply_atmospheric_corrections(observations, rx_lla, gps_tow, iono_params)
%APPLY_ATMOSPHERIC_CORRECTIONS Apply ionosphere and troposphere corrections.
%   corrected_obs = APPLY_ATMOSPHERIC_CORRECTIONS(observations, rx_lla, gps_tow, iono_params)
%   updates the pseudorange of each observation:
%     rho_corrected = rho_raw - delay_iono - delay_tropo
%
%   Additional fields are filled:
%   - raw_pseudorange
%   - corrected_pseudorange
%   - elevation
%   - azimuth
%   - iono_delay
%   - tropo_delay

    if nargin < 4
        iono_params = [];
    end

    if ~isstruct(observations)
        error('apply_atmospheric_corrections:InvalidObservations', ...
            'observations must be a struct array.');
    end
    validateattributes(rx_lla, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'rx_lla');
    validateattributes(gps_tow, {'numeric'}, {'scalar', 'real'}, mfilename, 'gps_tow');

    use_iono = isstruct(iono_params) && isfield(iono_params, 'alpha') && isfield(iono_params, 'beta');
    if use_iono
        validateattributes(iono_params.alpha, {'numeric'}, {'vector', 'numel', 4, 'real'});
        validateattributes(iono_params.beta, {'numeric'}, {'vector', 'numel', 4, 'real'});
    end

    rx_lla = double(rx_lla(:));
    rx_ecef = lla_to_ecef(deg2rad(rx_lla(1)), deg2rad(rx_lla(2)), rx_lla(3));
    corrected_obs = observations;

    for sat_index = 1:numel(observations)
        sat_pos = double(observations(sat_index).sat_pos(:));
        [elevation_rad, azimuth_rad] = compute_elevation_azimuth(rx_ecef, sat_pos);

        if use_iono
            iono_delay_m = klobuchar_correction(rx_lla, sat_pos, gps_tow, iono_params.alpha, iono_params.beta);
        else
            iono_delay_m = 0;
        end

        tropo_delay_m = saastamoinen_correction(rx_lla, sat_pos);
        raw_pseudorange = double(observations(sat_index).pseudorange);
        corrected_pseudorange = raw_pseudorange - iono_delay_m - tropo_delay_m;

        corrected_obs(sat_index).raw_pseudorange = raw_pseudorange;
        corrected_obs(sat_index).corrected_pseudorange = corrected_pseudorange;
        corrected_obs(sat_index).pseudorange = corrected_pseudorange;
        corrected_obs(sat_index).elevation = elevation_rad;
        corrected_obs(sat_index).azimuth = azimuth_rad;
        corrected_obs(sat_index).iono_delay = iono_delay_m;
        corrected_obs(sat_index).tropo_delay = tropo_delay_m;
    end
end
