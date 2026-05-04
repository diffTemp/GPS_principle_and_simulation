function pos_enu = ecef_to_enu(pos_ecef, ref_ecef)
%ECEF_TO_ENU Convert an ECEF point to ENU coordinates relative to ref_ecef.

    validateattributes(pos_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'pos_ecef');
    validateattributes(ref_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'ref_ecef');

    pos_ecef = double(pos_ecef(:));
    ref_ecef = double(ref_ecef(:));
    [lat, lon, ~] = ecef_to_lla(ref_ecef);
    R = ecef_to_enu_matrix(lat, lon);
    pos_enu = R * (pos_ecef - ref_ecef);
end
