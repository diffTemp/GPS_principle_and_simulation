function [elevation, azimuth] = compute_elevation_azimuth(rx_ecef, sat_ecef)
%COMPUTE_ELEVATION_AZIMUTH Compute satellite elevation and azimuth.
%   [elevation, azimuth] = COMPUTE_ELEVATION_AZIMUTH(rx_ecef, sat_ecef)
%   converts the satellite line-of-sight vector into the local ENU frame of
%   the receiver, then computes:
%   - elevation in radians
%   - azimuth in radians, clockwise from north in [0, 2*pi)

    validateattributes(rx_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'rx_ecef');
    validateattributes(sat_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'sat_ecef');

    rx_ecef = double(rx_ecef(:));
    sat_ecef = double(sat_ecef(:));

    los_enu = ecef_to_enu(sat_ecef, rx_ecef);
    east = los_enu(1);
    north = los_enu(2);
    up = los_enu(3);

    horizontal_range = hypot(east, north);
    elevation = atan2(up, horizontal_range);
    azimuth = atan2(east, north);
    if azimuth < 0
        azimuth = azimuth + 2 * pi;
    end
end
