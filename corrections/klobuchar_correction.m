function delay_iono = klobuchar_correction(rx_lla, sat_pos_ecef, gps_tow, alpha, beta)
%KLOBUCHAR_CORRECTION Compute ionospheric delay using the Klobuchar model.
%   delay_iono = KLOBUCHAR_CORRECTION(rx_lla, sat_pos_ecef, gps_tow, alpha, beta)
%   implements the ICD-GPS-200 Klobuchar broadcast model.
%
%   Inputs:
%   - rx_lla      : [lat_deg, lon_deg, alt_m]
%   - sat_pos_ecef: [x, y, z] meters
%   - gps_tow     : GPS time-of-week in seconds
%   - alpha       : 4-element Klobuchar alpha vector
%   - beta        : 4-element Klobuchar beta vector
%
%   Output:
%   - delay_iono  : slant ionospheric delay in meters

    validateattributes(rx_lla, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'rx_lla');
    validateattributes(sat_pos_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'sat_pos_ecef');
    validateattributes(gps_tow, {'numeric'}, {'scalar', 'real'}, mfilename, 'gps_tow');
    validateattributes(alpha, {'numeric'}, {'vector', 'numel', 4, 'real'}, ...
        mfilename, 'alpha');
    validateattributes(beta, {'numeric'}, {'vector', 'numel', 4, 'real'}, ...
        mfilename, 'beta');

    rx_lla = double(rx_lla(:));
    sat_pos_ecef = double(sat_pos_ecef(:));
    alpha = double(alpha(:));
    beta = double(beta(:));

    rx_ecef = lla_to_ecef(deg2rad(rx_lla(1)), deg2rad(rx_lla(2)), rx_lla(3));
    [elevation_rad, azimuth_rad] = compute_elevation_azimuth(rx_ecef, sat_pos_ecef);

    % Klobuchar uses semicircle units for latitude, longitude, and elevation.
    lat_u_sc = deg2rad(rx_lla(1)) / pi;
    lon_u_sc = deg2rad(rx_lla(2)) / pi;
    elevation_sc = elevation_rad / pi;
    azimuth_rad = mod(azimuth_rad, 2 * pi);

    psi = 0.0137 / (elevation_sc + 0.11) - 0.022;
    phi_i = lat_u_sc + psi * cos(azimuth_rad);
    phi_i = min(max(phi_i, -0.416), 0.416);

    lambda_i = lon_u_sc + psi * sin(azimuth_rad) / cos(phi_i * pi);
    phi_m = phi_i + 0.064 * cos((lambda_i - 1.617) * pi);

    local_time = 43200 * lambda_i + double(gps_tow);
    local_time = mod(local_time, 86400);

    F = 1 + 16 * (0.53 - elevation_sc)^3;
    amp = alpha(1) + alpha(2) * phi_m + alpha(3) * phi_m^2 + alpha(4) * phi_m^3;
    amp = max(amp, 0);

    per = beta(1) + beta(2) * phi_m + beta(3) * phi_m^2 + beta(4) * phi_m^3;
    per = max(per, 72000);

    x = 2 * pi * (local_time - 50400) / per;
    if abs(x) < 1.57
        vertical_delay_s = 5e-9 + amp * (1 - x^2 / 2 + x^4 / 24);
    else
        vertical_delay_s = 5e-9;
    end

    c = 299792458;
    delay_iono = F * vertical_delay_s * c;
end
