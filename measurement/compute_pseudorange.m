function pseudorange = compute_pseudorange(tx_time, rx_time, dt_sv)
%COMPUTE_PSEUDORANGE Compute the GPS pseudorange in meters.
%   pseudorange = COMPUTE_PSEUDORANGE(tx_time, rx_time, dt_sv) uses
%     rho = (rx_time - (tx_time + dt_sv)) * c
%   with c = 299792458 m/s.

    validateattributes(tx_time, {'numeric'}, {'scalar', 'real'}, mfilename, 'tx_time');
    validateattributes(rx_time, {'numeric'}, {'scalar', 'real'}, mfilename, 'rx_time');
    validateattributes(dt_sv, {'numeric'}, {'scalar', 'real'}, mfilename, 'dt_sv');

    c = 299792458;
    pseudorange = (double(rx_time) - (double(tx_time) + double(dt_sv))) * c;
end
