function dt_sv = satellite_clock_correction(tx_time, eph)
%SATELLITE_CLOCK_CORRECTION Compute GPS satellite clock correction.
%   dt_sv = SATELLITE_CLOCK_CORRECTION(tx_time, eph) evaluates the standard
%   broadcast clock model:
%     dt = af0 + af1*(t-toc) + af2*(t-toc)^2 + dt_rel - T_GD
%
%   The relativistic correction follows ICD-GPS-200:
%     dt_rel = F * e * sqrt(A) * sin(Ek)
%   where F = -4.442807633e-10 s/sqrt(m).

    validateattributes(tx_time, {'numeric'}, {'scalar', 'real'}, mfilename, 'tx_time');
    validate_ephemeris_fields(eph);

    tk_clock = wrap_to_half_week(tx_time - double(eph.toc));
    sqrt_a = get_sqrt_a(eph);
    semi_major_axis = sqrt_a ^ 2;
    mu = 3.986005e14;
    n0 = sqrt(mu / semi_major_axis^3);
    mean_motion = n0 + double(eph.Delta_n);

    tk_orbit = wrap_to_half_week(tx_time - double(eph.toe));
    mean_anomaly = double(eph.M0) + mean_motion * tk_orbit;
    eccentric_anomaly = solve_kepler(mean_anomaly, double(eph.e));

    F = -4.442807633e-10;
    dt_relativistic = F * double(eph.e) * sqrt_a * sin(eccentric_anomaly);

    dt_sv = double(eph.af0) ...
        + double(eph.af1) * tk_clock ...
        + double(eph.af2) * tk_clock^2 ...
        + dt_relativistic ...
        - double(eph.T_GD);
end

function sqrt_a = get_sqrt_a(eph)
    if isfield(eph, 'sqrtA') && ~isempty(eph.sqrtA)
        sqrt_a = double(eph.sqrtA);
    elseif isfield(eph, 'A') && ~isempty(eph.A)
        sqrt_a = sqrt(double(eph.A));
    else
        error('satellite_clock_correction:MissingAxis', ...
            'Ephemeris must contain sqrtA or A.');
    end
end

function eccentric_anomaly = solve_kepler(mean_anomaly, eccentricity)
    eccentric_anomaly = mean_anomaly;
    for iteration = 1:50
        residual = eccentric_anomaly - eccentricity * sin(eccentric_anomaly) - mean_anomaly;
        derivative = 1 - eccentricity * cos(eccentric_anomaly);
        correction = residual / derivative;
        eccentric_anomaly = eccentric_anomaly - correction;
        if abs(correction) < 1e-12
            return;
        end
    end

    error('satellite_clock_correction:KeplerNotConverged', ...
        'Kepler equation did not converge.');
end

function delta_t = wrap_to_half_week(delta_t)
    gps_half_week_s = 302400;
    gps_week_s = 604800;
    if delta_t > gps_half_week_s
        delta_t = delta_t - gps_week_s;
    elseif delta_t < -gps_half_week_s
        delta_t = delta_t + gps_week_s;
    end
end

function validate_ephemeris_fields(eph)
    required_fields = {'toe', 'toc', 'af0', 'af1', 'af2', 'T_GD', 'A', 'Delta_n', 'M0', 'e'};
    for field_index = 1:numel(required_fields)
        if ~isfield(eph, required_fields{field_index})
            error('satellite_clock_correction:MissingField', ...
                'Ephemeris is missing field "%s".', required_fields{field_index});
        end
    end
end
