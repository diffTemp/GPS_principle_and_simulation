function pos_ecef = lla_to_ecef(lat, lon, alt)
%LLA_TO_ECEF Convert geodetic latitude/longitude/altitude to ECEF.
%   lat, lon are in radians; alt is in meters.

    validateattributes(lat, {'numeric'}, {'scalar', 'real'}, mfilename, 'lat');
    validateattributes(lon, {'numeric'}, {'scalar', 'real'}, mfilename, 'lon');
    validateattributes(alt, {'numeric'}, {'scalar', 'real'}, mfilename, 'alt');

    [a, ~, e2] = wgs84_params();
    sin_lat = sin(lat);
    cos_lat = cos(lat);
    cos_lon = cos(lon);
    sin_lon = sin(lon);

    N = a / sqrt(1 - e2 * sin_lat^2);

    pos_ecef = zeros(3, 1);
    pos_ecef(1) = (N + alt) * cos_lat * cos_lon;
    pos_ecef(2) = (N + alt) * cos_lat * sin_lon;
    pos_ecef(3) = (N * (1 - e2) + alt) * sin_lat;
end

function [a, f, e2] = wgs84_params()
    a = 6378137.0;
    f = 1 / 298.257223563;
    e2 = 2 * f - f^2;
end
