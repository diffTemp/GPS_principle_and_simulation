function dop = compute_dop(H, pos_ecef)
%COMPUTE_DOP Compute GDOP/PDOP/HDOP/VDOP/TDOP from covariance matrix H.

    validateattributes(H, {'numeric'}, {'size', [4, 4], 'real'}, mfilename, 'H');
    validateattributes(pos_ecef, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'pos_ecef');

    pos_ecef = double(pos_ecef(:));
    H = double(H);

    dop = struct();
    dop.GDOP = sqrt(trace(H));
    dop.PDOP = sqrt(H(1, 1) + H(2, 2) + H(3, 3));
    dop.TDOP = sqrt(H(4, 4));

    [lat, lon, ~] = ecef_to_lla(pos_ecef);
    R = ecef_to_enu_matrix(lat, lon);
    H_enu = R * H(1:3, 1:3) * R.';

    dop.HDOP = sqrt(H_enu(1, 1) + H_enu(2, 2));
    dop.VDOP = sqrt(H_enu(3, 3));
end
