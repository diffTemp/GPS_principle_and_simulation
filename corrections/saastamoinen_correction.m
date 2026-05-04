function delay_tropo = saastamoinen_correction(rx_lla, sat_pos_ecef, varargin)
%SAASTAMOINEN_CORRECTION Compute tropospheric delay with a Saastamoinen model.
%   delay_tropo = SAASTAMOINEN_CORRECTION(rx_lla, sat_pos_ecef, ...)
%   returns the slant tropospheric delay in meters.

    parser = inputParser();
    parser.addParameter('Pressure', 1013.25, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Temperature', 288.15, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Humidity', 0.5, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 1);
    parser.parse(varargin{:});

    validateattributes(rx_lla, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'rx_lla');
    validateattributes(sat_pos_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'sat_pos_ecef');

    pressure_hpa = double(parser.Results.Pressure);
    temperature_k = double(parser.Results.Temperature);
    humidity = double(parser.Results.Humidity);

    rx_lla = double(rx_lla(:));
    lat_rad = deg2rad(rx_lla(1));
    alt_m = rx_lla(3);

    rx_ecef = lla_to_ecef(lat_rad, deg2rad(rx_lla(2)), alt_m);
    [elevation_rad, ~] = compute_elevation_azimuth(rx_ecef, sat_pos_ecef);

    elevation_for_mapping = max(elevation_rad, deg2rad(5));
    mapping_function = 1 / sin(elevation_for_mapping);

    zhd = 0.0022768 * pressure_hpa / ...
        (1 - 0.00266 * cos(2 * lat_rad) - 0.00028 * alt_m / 1000);

    temperature_c = temperature_k - 273.15;
    e_w = humidity * 6.108 * exp((17.15 * temperature_c) / (234.7 + temperature_c));
    zwd = 0.0022768 * (1255 / temperature_k + 0.05) * e_w;

    delay_tropo = (zhd + zwd) * mapping_function;
end
