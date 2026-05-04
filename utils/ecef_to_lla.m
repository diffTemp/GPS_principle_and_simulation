function [lat, lon, alt] = ecef_to_lla(pos_ecef)
%ECEF_TO_LLA Convert ECEF coordinates to geodetic latitude/longitude/altitude.
%   lat, lon are returned in radians; alt is in meters.

    validateattributes(pos_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'pos_ecef');

    pos_ecef = double(pos_ecef(:));
    x = pos_ecef(1);
    y = pos_ecef(2);
    z = pos_ecef(3);

    [a, f, e2] = wgs84_params();
    b = a * (1 - f);
    ep2 = (a^2 - b^2) / b^2;

    lon = atan2(y, x);
    p = hypot(x, y);

    if p < eps
        lat = sign(z) * pi / 2;
        alt = abs(z) - b;
        return;
    end

    theta = atan2(z * a, p * b);
    sin_theta = sin(theta);
    cos_theta = cos(theta);

    lat = atan2(z + ep2 * b * sin_theta^3, p - e2 * a * cos_theta^3);
    sin_lat = sin(lat);
    N = a / sqrt(1 - e2 * sin_lat^2);
    alt = p / cos(lat) - N;

    % One Bowring refinement is enough for this use case.
    lat_prev = lat;
    for iteration = 1:5
        sin_lat = sin(lat);
        N = a / sqrt(1 - e2 * sin_lat^2);
        alt = p / cos(lat) - N;
        lat = atan2(z, p * (1 - e2 * N / (N + alt)));
        if abs(lat - lat_prev) < 1e-12
            break;
        end
        lat_prev = lat;
    end
end

function [a, f, e2] = wgs84_params()
    a = 6378137.0;
    f = 1 / 298.257223563;
    e2 = 2 * f - f^2;
end
