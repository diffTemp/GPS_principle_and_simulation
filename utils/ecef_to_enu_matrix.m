function R = ecef_to_enu_matrix(lat, lon)
%ECEF_TO_ENU_MATRIX Rotation matrix from ECEF delta vectors to ENU.
%   lat and lon are in radians.

    validateattributes(lat, {'numeric'}, {'scalar', 'real'}, mfilename, 'lat');
    validateattributes(lon, {'numeric'}, {'scalar', 'real'}, mfilename, 'lon');

    sin_lat = sin(lat);
    cos_lat = cos(lat);
    sin_lon = sin(lon);
    cos_lon = cos(lon);

    R = [
        -sin_lon,              cos_lon,             0;
        -sin_lat * cos_lon,   -sin_lat * sin_lon,  cos_lat;
         cos_lat * cos_lon,    cos_lat * sin_lon,  sin_lat
    ];
end
